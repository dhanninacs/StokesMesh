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
#include "wordList.H"

namespace Foam
{

namespace plainLayers
{

//- The patches that ask for layers. `nLayers` in boundaryLayers is for every
//- patch; without it only the patches in patchBoundaryLayers get any.
wordList patches(const polyMeshGen& mesh, const dictionary& meshDict);

//- Put the first layer of cells on those patches
void add(polyMeshGen& mesh, const dictionary& meshDict);

//- Split it into the layers asked for, report what each patch got, and
//- repair the cells that came out badly
void refine(polyMeshGen& mesh, const dictionary& meshDict);

} // End namespace plainLayers

} // End namespace Foam

#endif

// ************************************************************************* //
