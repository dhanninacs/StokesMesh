/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "flatCellRemover.H"
#include "boolList.H"
#include "demandDrivenData.H"
#include "meshSurfaceEngine.H"
#include "polyMeshGenModifier.H"
#include "VRWGraph.H"

#include <algorithm>
#include <map>
#include <set>
#include <utility>
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace
{

typedef std::vector<label> faceKey;
typedef std::pair<label, label> edgeKey;

//- a face by its points, whatever its first point and direction
faceKey keyOf(const face& f)
{
    faceKey key(f.begin(), f.end());
    std::sort(key.begin(), key.end());
    return key;
}

edgeKey keyOf(const label a, const label b)
{
    return a < b ? edgeKey(a, b) : edgeKey(b, a);
}

vector areaOf(const face& f, const pointFieldPMG& p)
{
    vector sum(vector::zero);
    for(label i=1;i<f.size()-1;++i)
        sum += 0.5 * ((p[f[i]] - p[f[0]]) ^ (p[f[i+1]] - p[f[0]]));
    return sum;
}

point middleOf(const face& f, const pointFieldPMG& p)
{
    point sum(point::zero);
    forAll(f, i)
        sum += p[f[i]];
    return sum / f.size();
}

//- whether the faces form one piece, joined over edges
bool connected(const std::vector<const face*>& group)
{
    std::vector<std::set<edgeKey> > edges(group.size());
    for(size_t i=0;i<group.size();++i)
    {
        const face& f = *group[i];
        forAll(f, eI)
            edges[i].insert(keyOf(f[eI], f[f.fcIndex(eI)]));
    }

    std::vector<bool> reached(group.size(), false);
    std::vector<size_t> front(1, 0);
    reached[0] = true;
    size_t nReached(1);

    while( !front.empty() )
    {
        const size_t at = front.back();
        front.pop_back();
        for(size_t i=0;i<group.size();++i)
        {
            if( reached[i] )
                continue;
            for(const edgeKey& e : edges[at])
                if( edges[i].count(e) )
                {
                    reached[i] = true;
                    ++nReached;
                    front.push_back(i);
                    break;
                }
        }
    }

    return nReached == group.size();
}

} // End anonymous namespace

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

flatCellRemover::flatCellRemover(polyMeshGen& mesh, const scalar tolerance)
:
    mesh_(mesh),
    tolerance_(tolerance)
{}

label flatCellRemover::patchOfFlatCell
(
    const meshSurfaceEngine& mse,
    const labelList& bndFaceOf,
    const label cellI
) const
{
    const faceListPMG& faces = mesh_.faces();
    const pointFieldPMG& points = mesh_.points();
    const labelList& bp = mse.bp();
    const labelList& facePatch = mse.boundaryFacePatches();
    const cell& c = mesh_.cells()[cellI];

    std::vector<const face*> outside, inside;
    label patchI(-1);

    forAll(c, fI)
    {
        const face& f = faces[c[fI]];
        const label bfI = bndFaceOf[c[fI]];

        if( bfI < 0 )
        {
            inside.push_back(&f);
            forAll(f, pI)
                if( bp[f[pI]] < 0 )
                    return -1;
        }
        else
        {
            outside.push_back(&f);
            if( patchI >= 0 && facePatch[bfI] != patchI )
                return -1;
            patchI = facePatch[bfI];
        }
    }

    if( outside.empty() || inside.empty() )
        return -1;

    // Thickness, from the volume over the wall it stands on
    point centre(point::zero);
    forAll(c, fI)
        centre += middleOf(faces[c[fI]], points);
    centre /= c.size();

    const labelList& owner = mesh_.owner();
    scalar volume(0.0), wall(0.0);
    forAll(c, fI)
    {
        const face& f = faces[c[fI]];
        const vector a = areaOf(f, points);
        const scalar part = (a & (middleOf(f, points) - centre)) / 3.0;
        volume += owner[c[fI]] == cellI ? part : -part;
        if( bndFaceOf[c[fI]] >= 0 )
            wall += mag(a);
    }
    if( volume > tolerance_ * wall * ::sqrt(wall) )
        return -1;

    // The surface has to stay one sheet when the inner faces take the place
    // of the outer ones: both groups in one piece, no point that only the
    // inner ones hold, and no edge that would gain two more faces
    if( !connected(outside) || !connected(inside) )
        return -1;

    std::set<label> outerPoints;
    for(const face* f : outside)
        forAll(*f, pI)
            outerPoints.insert((*f)[pI]);

    std::map<edgeKey, label> innerEdges;
    for(const face* f : inside)
        forAll(*f, pI)
        {
            if( !outerPoints.count((*f)[pI]) )
                return -1;
            ++innerEdges[keyOf((*f)[pI], (*f)[f->fcIndex(pI)])];
        }

    const VRWGraph& pointEdges = mse.boundaryPointEdges();
    const edgeList& edges = mse.edges();
    for(const std::pair<const edgeKey, label>& e : innerEdges)
    {
        if( e.second != 2 )
            continue;
        const label bpI = bp[e.first.first];
        forAllRow(pointEdges, bpI, i)
        {
            const edge& be = edges[pointEdges(bpI, i)];
            if( keyOf(be.start(), be.end()) == e.first )
                return -1;
        }
    }

    return patchI;
}

label flatCellRemover::removeOnce()
{
    std::map<faceKey, label> patchOfFace;
    boolList removeCell(mesh_.cells().size(), false);
    label nRemoved(0);

    {
        const meshSurfaceEngine mse(mesh_);
        const faceListPMG& faces = mesh_.faces();
        const labelList& owner = mesh_.owner();
        const labelList& neighbour = mesh_.neighbour();
        const labelList& facePatch = mse.boundaryFacePatches();
        const labelList& faceOwner = mse.faceOwners();
        const label start = mesh_.nInternalFaces();

        // made here, not inside the parallel loop below
        mse.bp();
        mse.boundaryPointEdges();
        mse.edges();

        labelList bndFaceOf(faces.size(), -1);
        forAll(facePatch, bfI)
            bndFaceOf[start + bfI] = bfI;

        labelList flat(facePatch.size(), -1);
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 100)
        # endif
        forAll(faceOwner, bfI)
            flat[bfI] = patchOfFlatCell(mse, bndFaceOf, faceOwner[bfI]);

        // No two neighbours in one pass: each was judged with the other there
        boolList nearRemoved(mesh_.points().size(), false);
        forAll(faceOwner, bfI)
        {
            const label cellI = faceOwner[bfI];
            if( flat[bfI] < 0 || removeCell[cellI] )
                continue;

            const cell& c = mesh_.cells()[cellI];
            bool free(true);
            forAll(c, fI)
            {
                const face& f = faces[c[fI]];
                forAll(f, pI)
                    if( nearRemoved[f[pI]] )
                        free = false;
            }
            if( !free )
                continue;

            removeCell[cellI] = true;
            ++nRemoved;
            forAll(c, fI)
            {
                const face& f = faces[c[fI]];
                forAll(f, pI)
                    nearRemoved[f[pI]] = true;
                if( bndFaceOf[c[fI]] < 0 )
                    patchOfFace[keyOf(f)] = flat[bfI];
            }
        }

        if( nRemoved == 0 )
            return 0;

        forAll(facePatch, bfI)
            if( !removeCell[owner[start + bfI]] )
                patchOfFace[keyOf(faces[start + bfI])] = facePatch[bfI];

        (void)neighbour;
    }

    // Removing cells puts every boundary face into one patch
    const PtrList<boundaryPatch>& patches = mesh_.boundaries();
    wordList names(patches.size()), types(patches.size());
    forAll(patches, patchI)
    {
        names[patchI] = patches[patchI].patchName();
        types[patchI] = patches[patchI].patchType();
    }

    polyMeshGenModifier modifier(mesh_);
    modifier.removeCells(removeCell);

    VRWGraph newFaces;
    labelLongList newOwners, newPatches;
    {
        const faceListPMG& faces = mesh_.faces();
        const labelList& owner = mesh_.owner();
        for(label faceI=mesh_.nInternalFaces();faceI<faces.size();++faceI)
        {
            const std::map<faceKey, label>::const_iterator it =
                patchOfFace.find(keyOf(faces[faceI]));
            if( it == patchOfFace.end() )
                FatalErrorIn("label flatCellRemover::removeOnce()")
                    << "Face " << faces[faceI] << " belongs to no patch"
                    << abort(FatalError);
            newFaces.appendList(faces[faceI]);
            newOwners.append(owner[faceI]);
            newPatches.append(it->second);
        }
    }

    modifier.replaceBoundary(names, newFaces, newOwners, newPatches);
    PtrList<boundaryPatch>& newBoundaries = modifier.boundariesAccess();
    forAll(types, patchI)
        newBoundaries[patchI].patchType() = types[patchI];

    modifier.removeUnusedVertices();
    mesh_.clearAddressingData();

    return nRemoved;
}

label flatCellRemover::remove()
{
    // The faces on processor boundaries would have to agree between the two
    // sides, which this does not arrange
    if( Pstream::parRun() )
        return 0;

    label total(0);
    for(label pass=0;pass<10;++pass)
    {
        const label n = removeOnce();
        if( n == 0 )
            break;
        total += n;
    }

    if( total )
        Info << "Removed " << total << " cells that lay flat in a wall" << endl;

    return total;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
