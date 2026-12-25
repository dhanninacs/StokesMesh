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

void plainLayers::add(polyMeshGen& mesh, const dictionary& meshDict)
{
    // Without any settings every wall still gets one row of cells of its own,
    // which is what makes the cells there follow the surface
    if( !meshDict.isDict("boundaryLayers") )
    {
        classicBoundaryLayers(mesh).addLayerForAllPatches();
        return;
    }

    const wordList names = patches(mesh, meshDict);
    if( names.empty() )
        return;

    Info << "Putting layers on " << names << endl;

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
    if( patches(mesh, meshDict).empty() )
        return;

    labelLongList pointsInLayer;
    {
        classicRefineBoundaryLayers layers(mesh);
        classicRefineBoundaryLayers::readSettings(meshDict, layers);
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
