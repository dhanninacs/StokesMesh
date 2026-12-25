/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::flatCellRemover

Description
    Removes cells that lie entirely in the surface.

    When the template's cells are fitted to a flat wall, a cell can end up
    with every one of its points on that wall. It then has no thickness, and
    no movement of its points can give it one while they stay on the wall:
    the untangler tries until it gives up, and checkMesh reports a cell of
    enormous aspect ratio. Without the cell, the faces behind it become the
    wall. They already lie on it, so the shape of the domain is unchanged.

SourceFiles
    flatCellRemover.C

\*---------------------------------------------------------------------------*/

#ifndef flatCellRemover_H
#define flatCellRemover_H

#include "polyMeshGen.H"
#include "labelList.H"

namespace Foam
{

class meshSurfaceEngine;

class flatCellRemover
{
    // Private data

        polyMeshGen& mesh_;

        //- a cell is flat when its volume is below this part of the volume a
        //- cube standing on the same area of wall would have
        const scalar tolerance_;

    // Private member functions

        //- the patch of a flat cell that can go, or -1
        label patchOfFlatCell
        (
            const meshSurfaceEngine& mse,
            const labelList& bndFaceOf,
            const label cellI
        ) const;

        //- one pass over the mesh; returns the number of cells removed
        label removeOnce();

public:

        flatCellRemover(polyMeshGen& mesh, const scalar tolerance = 0.05);

        //- Remove flat cells until none is left; returns how many went
        label remove();
};

} // End namespace Foam

#endif

// ************************************************************************* //
