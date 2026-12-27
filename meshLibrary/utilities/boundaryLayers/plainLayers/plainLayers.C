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
#include "meshSurfaceEngine.H"
#include "polyMeshGenChecks.H"
#include "polyMeshGenModifier.H"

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

        layers.refineLayers();
        layers.pointsInBndLayer(pointsInLayer);
    }

    const heldWalls walls(mesh);

    {
        meshOptimizer optimizer(mesh);
        optimizer.lockPoints(pointsInLayer);
        if( holdWalls )
            optimizer.lockPoints(wallPoints(mesh));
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
            optimizer.lockPoints(wallPoints(mesh));
        optimizer.untangleMeshFV(holdWalls ? 1 : 2, holdWalls ? 10 : 50, 1, true);
    }

    if( holdWalls )
        walls.restore();
}

} // End namespace Foam

// ************************************************************************* //
