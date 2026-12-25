/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Description
    Boundary layers made by cfMesh's own method, the way all three volume
    meshers use it: one layer of cells is put on the walls that ask for
    layers, and split into as many as they want once the mesh is smooth.

SourceFiles
    plainLayers.C

\*---------------------------------------------------------------------------*/

#ifndef plainLayers_H
#define plainLayers_H

#include "polyMeshGen.H"
#include "pointField.H"
#include "wordList.H"

namespace Foam
{

namespace plainLayers
{

//- The patches that ask for layers. `nLayers` in boundaryLayers is for every
//- patch; without it only the patches in patchBoundaryLayers get any.
wordList patches(const polyMeshGen& mesh, const dictionary& meshDict);

//- The other patches that go on from these without a corner
wordList smoothNeighbours(polyMeshGen& mesh, const wordList& names);

//- Put the first layer of cells on those patches
void add(polyMeshGen& mesh, const dictionary& meshDict);

//- The points on patches of type wall
labelLongList wallPoints(const polyMeshGen& mesh);

//- Where those points are, to put them back: not every step of the optimisers
//- leaves a locked point alone
class heldWalls
{
    polyMeshGen& mesh_;
    const labelLongList points_;
    pointField where_;

public:

    explicit heldWalls(polyMeshGen& mesh);

    void restore() const;
};

//- Split it into the layers asked for, report what each patch got, and
//- repair the cells that came out badly. With holdWalls no point of a wall
//- moves, not even for a cell that stays bad: another mesh has that wall too
void refine
(
    polyMeshGen& mesh,
    const dictionary& meshDict,
    const bool holdWalls = false
);

} // End namespace plainLayers

} // End namespace Foam

#endif

// ************************************************************************* //
