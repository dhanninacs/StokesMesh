/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "plainLayers.H"
#include "classicBoundaryLayers.H"
#include "classicRefineBoundaryLayers.H"
#include "meshOptimizer.H"
#include "meshReport.H"
#include "meshSurfaceEngine.H"
#include "polyMeshGenChecks.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"

#include <map>
#include <set>
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

wordList plainLayers::patches
(
    const polyMeshGen& mesh,
    const dictionary& meshDict
)
{
    const PtrList<boundaryPatch>& boundaries = mesh.boundaries();
    wordList names(boundaries.size());
    label n(0);

    if( meshDict.isDict("boundaryLayers") )
    {
        const dictionary& layers = meshDict.subDict("boundaryLayers");
        const label everywhere =
            layers.found("nLayers") ? readLabel(layers.lookup("nLayers")) : 0;

        forAll(boundaries, patchI)
        {
            const word& name = boundaries[patchI].patchName();
            label wanted(everywhere);

            if( layers.isDict("patchBoundaryLayers") )
            {
                const dictionary& own = layers.subDict("patchBoundaryLayers");
                if( own.isDict(name) && own.subDict(name).found("nLayers") )
                    wanted = readLabel(own.subDict(name).lookup("nLayers"));
            }

            if( wanted > 0 )
                names[n++] = name;
        }
    }

    names.setSize(n);
    return names;
}

wordList plainLayers::smoothNeighbours
(
    polyMeshGen& mesh,
    const wordList& names
)
{
    // Walls that meet at less than this angle, in degrees, count as one
    const scalar cosAngle = Foam::cos(40.0*M_PI/180.0);

    const PtrList<boundaryPatch>& boundaries = mesh.boundaries();
    const label nPatches = boundaries.size();

    // How many edges each pair of patches shares, and how many are smooth
    labelList shared(nPatches*nPatches, 0), smooth(nPatches*nPatches, 0);
    {
        const meshSurfaceEngine surface(mesh);
        const VRWGraph& edgeFaces = surface.edgeFaces();
        const labelList& patchOf = surface.boundaryFacePatches();
        const vectorField& normals = surface.faceNormals();

        forAll(edgeFaces, edgeI)
        {
            if( edgeFaces.sizeOfRow(edgeI) != 2 )
                continue;

            const label a = edgeFaces(edgeI, 0), b = edgeFaces(edgeI, 1);
            const label pa = patchOf[a], pb = patchOf[b];
            if( pa == pb )
                continue;

            const label pair = min(pa, pb)*nPatches + max(pa, pb);
            ++shared[pair];
            if
            (
                (normals[a] & normals[b])
              > cosAngle*mag(normals[a])*mag(normals[b])
            )
                ++smooth[pair];
        }
    }
    forAll(shared, pairI)
    {
        reduce(shared[pairI], sumOp<label>());
        reduce(smooth[pairI], sumOp<label>());
    }

    boolList reached(nPatches, false);
    forAll(names, nameI)
        reached[mesh.getPatchID(names[nameI])] = true;
    const boolList asked(reached);

    // From patch to patch, as far as the surface goes on without a corner
    bool changed;
    do
    {
        changed = false;
        for(label a=0;a<nPatches;++a)
            for(label b=a+1;b<nPatches;++b)
            {
                const label pair = a*nPatches + b;
                if
                (
                    reached[a] != reached[b]
                 && shared[pair] > 0
                 && 2*smooth[pair] > shared[pair]
                )
                {
                    reached[a] = reached[b] = true;
                    changed = true;
                }
            }
    } while( changed );

    wordList found(nPatches);
    label n(0);
    forAll(boundaries, patchI)
    {
        const word& type = boundaries[patchI].patchType();
        if
        (
            reached[patchI] && !asked[patchI]
         && type != "empty" && type != "wedge" && type != "symmetryPlane"
        )
            found[n++] = boundaries[patchI].patchName();
    }
    found.setSize(n);
    return found;
}

void plainLayers::add(polyMeshGen& mesh, const dictionary& meshDict)
{
    // Without any settings every wall still gets one row of cells of its own,
    // which is what makes the cells there follow the surface
    if( !meshDict.isDict("boundaryLayers") )
    {
        classicBoundaryLayers(mesh).addLayerForAllPatches();
        return;
    }

    wordList names = patches(mesh, meshDict);
    if( names.empty() )
        return;

    Info << "Putting layers on " << names << endl;

    // Layers that stop in the middle of a smooth wall leave badly skewed
    // cells there. One row of whole cells on the other side lets them end.
    const wordList beside = smoothNeighbours(mesh, names);
    if( beside.size() )
    {
        Info << "One row of whole cells on " << beside
             << ", which the layers run into without a corner" << endl;
        names.append(beside);
    }

    classicBoundaryLayers(mesh).addLayerForPatches(names);
}

labelLongList plainLayers::wallPoints(const polyMeshGen& mesh)
{
    const PtrList<boundaryPatch>& boundaries = mesh.boundaries();
    const faceListPMG& faces = mesh.faces();
    boolList isOn(mesh.points().size(), false);

    forAll(boundaries, patchI)
    {
        if( boundaries[patchI].patchType() != "wall" )
            continue;

        const label start = boundaries[patchI].patchStart();
        const label end = start + boundaries[patchI].patchSize();
        for(label faceI=start;faceI<end;++faceI)
        {
            const face& f = faces[faceI];
            forAll(f, pI)
                isOn[f[pI]] = true;
        }
    }

    labelLongList found;
    forAll(isOn, pointI)
    {
        if( isOn[pointI] )
            found.append(pointI);
    }

    return found;
}

plainLayers::heldWalls::heldWalls(polyMeshGen& mesh)
:
    mesh_(mesh),
    points_(wallPoints(mesh)),
    where_(points_.size())
{
    forAll(points_, i)
        where_[i] = mesh_.points()[points_[i]];
}

void plainLayers::heldWalls::restore() const
{
    pointFieldPMG& points = polyMeshGenModifier(mesh_).pointsAccess();

    forAll(points_, i)
        points[points_[i]] = where_[i];

    mesh_.clearAddressingData();
}

namespace
{

//- All there is of a mesh, to go back to
class savedMesh
{
    pointField points_;
    faceList faces_;
    cellList cells_;
    labelList start_, size_;
    std::map<label, meshSubset> pointSubsets_, faceSubsets_, cellSubsets_;

public:

    explicit savedMesh(polyMeshGen& mesh)
    :
        points_(mesh.points().size()),
        faces_(mesh.faces().size()),
        cells_(mesh.cells().size()),
        start_(mesh.boundaries().size()),
        size_(mesh.boundaries().size())
    {
        forAll(points_, i)
            points_[i] = mesh.points()[i];
        forAll(faces_, i)
            faces_[i] = mesh.faces()[i];
        forAll(cells_, i)
            cells_[i] = mesh.cells()[i];
        forAll(start_, i)
        {
            start_[i] = mesh.boundaries()[i].patchStart();
            size_[i] = mesh.boundaries()[i].patchSize();
        }

        polyMeshGenModifier now(mesh);
        pointSubsets_ = now.pointSubsetsAccess();
        faceSubsets_ = now.faceSubsetsAccess();
        cellSubsets_ = now.cellSubsetsAccess();
    }

    void restore(polyMeshGen& mesh) const
    {
        polyMeshGenModifier now(mesh);
        now.pointsAccess().setSize(points_.size());
        forAll(points_, i)
            now.pointsAccess()[i] = points_[i];
        now.facesAccess().setSize(faces_.size());
        forAll(faces_, i)
            now.facesAccess()[i] = faces_[i];
        now.cellsAccess().setSize(cells_.size());
        forAll(cells_, i)
            now.cellsAccess()[i] = cells_[i];
        forAll(start_, i)
        {
            now.boundariesAccess()[i].patchStart() = start_[i];
            now.boundariesAccess()[i].patchSize() = size_[i];
        }
        now.pointSubsetsAccess() = pointSubsets_;
        now.faceSubsetsAccess() = faceSubsets_;
        now.cellSubsetsAccess() = cellSubsets_;
        now.clearAll();
    }

    label nPoints() const { return points_.size(); }

    //- The boundary faces of the saved mesh that the cells at each of these
    //- faces of the mesh made from it stand on. Its points are the first ones
    //- there. With layers from two walls a wall is cut up too, so go by points
    void under
    (
        const polyMeshGen& mesh,
        const labelHashSet& wrong,
        const wordHashSet& layered,
        std::set<label>& found
    ) const
    {
        const label nInternal = start_.size() ? start_[0] : 0;
        std::vector<std::vector<label>> facesAt(points_.size());
        forAll(start_, patchI)
        {
            if( !layered.found(mesh.boundaries()[patchI].patchName()) )
                continue;
            for(label i=0;i<size_[patchI];++i)
            {
                const face& f = faces_[start_[patchI] + i];
                forAll(f, pI)
                    facesAt[f[pI]].push_back(start_[patchI] + i - nInternal);
            }
        }

        const std::set<label> known(found);
        const faceListPMG& faces = mesh.faces();
        const cellListPMG& cells = mesh.cells();
        const labelList& owner = mesh.owner();
        const labelList& neighbour = mesh.neighbour();

        forAllConstIter(labelHashSet, wrong, it)
        {
            std::set<label> seen, onWall;
            std::vector<label> ring;
            ring.push_back(owner[it.key()]);
            if( neighbour[it.key()] >= 0 )
                ring.push_back(neighbour[it.key()]);
            seen.insert(ring.begin(), ring.end());

            // From cell to cell until some of them stand on a wall
            for(label step=0; step<20 && onWall.empty() && ring.size(); ++step)
            {
                std::vector<label> next;
                for(const label cellI : ring)
                {
                    const cell& c = cells[cellI];
                    forAll(c, fI)
                    {
                        const face& f = faces[c[fI]];
                        forAll(f, pI)
                            if( f[pI] < nPoints() && facesAt[f[pI]].size() )
                                onWall.insert(f[pI]);

                        const label o = owner[c[fI]], n = neighbour[c[fI]];
                        const label other = (o == cellI ? n : o);
                        if( other >= 0 && seen.insert(other).second )
                            next.push_back(other);
                    }
                }
                ring.swap(next);
            }

            // Those with the most of these points, or where that is done
            // already all that touch them
            std::map<label, label> many;
            label most(0);
            for(const label pointI : onWall)
                for(const label bfI : facesAt[pointI])
                    most = Foam::max(most, ++many[bfI]);
            bool isNew(false);
            for(const auto& one : many)
                if( one.second >= Foam::min(most, label(3)) )
                    isNew = isNew || !known.count(one.first);
            for(const auto& one : many)
                if( !isNew || one.second >= Foam::min(most, label(3)) )
                    found.insert(one.first);
        }
    }
};

} // End anonymous namespace

//- Split the row on the walls and repair it. At `whole` it stays as it is
static void splitAndRepair
(
    polyMeshGen& mesh,
    const dictionary& meshDict,
    const wordList& names,
    const labelLongList& whole,
    const bool holdWalls
)
{
    labelLongList pointsInLayer;
    {
        classicRefineBoundaryLayers layers(mesh);
        classicRefineBoundaryLayers::readSettings(meshDict, layers);

        // Nothing is split where nobody asked for layers
        const PtrList<boundaryPatch>& boundaries = mesh.boundaries();
        wordHashSet asked(names);
        forAll(boundaries, patchI)
        {
            const word& name = boundaries[patchI].patchName();
            if( !asked.found(name) )
            {
                layers.setNumberOfLayersForPatch(name, 1);
                layers.setInteruptForPatch(name);
            }
        }

        if( holdWalls )
            layers.holdWalls();
        layers.keepWhole(whole);

        layers.refineLayers();
        layers.pointsInBndLayer(pointsInLayer);
    }

    const plainLayers::heldWalls walls(mesh);

    {
        meshOptimizer optimizer(mesh);
        optimizer.lockPoints(pointsInLayer);
        if( holdWalls )
            optimizer.lockPoints(plainLayers::wallPoints(mesh));
        optimizer.untangleBoundaryLayer();
    }

    // With the layers held still a few cells between them can stay inside
    // out. Those are worth more than exact layer heights just there.
    labelHashSet wrong;
    polyMeshGenChecks::checkFacePyramids(mesh, false, VSMALL, &wrong);
    if( returnReduce(wrong.size(), sumOp<label>()) )
    {
        Info << "Letting the layers move at " << wrong.size()
             << " faces that are still wrong" << endl;
        meshOptimizer optimizer(mesh);
        if( holdWalls )
            optimizer.lockPoints(plainLayers::wallPoints(mesh));
        optimizer.untangleMeshFV(holdWalls ? 1 : 2, holdWalls ? 10 : 50, 1, true);
    }

    if( holdWalls )
        walls.restore();
}

void plainLayers::refine
(
    polyMeshGen& mesh,
    const dictionary& meshDict,
    const bool holdWalls
)
{
    const wordList names = patches(mesh, meshDict);
    if( names.empty() )
        return;

    labelLongList whole;
    if( Pstream::parRun() )
    {
        splitAndRepair(mesh, meshDict, names, whole, holdWalls);
        return;
    }

    // In a crack or behind a thin edge the row can be squeezed so much that
    // slices of it turn inside out. It is better left whole there
    const savedMesh before(mesh);
    const wordHashSet layered(names);
    std::set<label> found;
    for(label round=0;;++round)
    {
        splitAndRepair(mesh, meshDict, names, whole, holdWalls);

        labelHashSet wrong;
        polyMeshGenChecks::checkFacePyramids(mesh, false, VSMALL, &wrong);
        {
            vectorField centres;
            scalarField skewness;
            boolList wrongWay;
            faceFaults(mesh, centres, skewness, wrongWay);
            forAll(skewness, faceI)
                if( wrongWay[faceI] || skewness[faceI] > 4.0 )
                    wrong.insert(faceI);
        }
        if( wrong.empty() || round == 4 )
            break;

        before.under(mesh, wrong, layered, found);
        if( label(found.size()) == whole.size() )
            break;

        Info << "Layers folded or badly skewed at " << wrong.size()
             << " faces: again, with whole cells there" << endl;
        whole.clear();
        for(const label bfI : found)
            whole.append(bfI);
        before.restore(mesh);
    }
}

} // End namespace Foam

// ************************************************************************* //
