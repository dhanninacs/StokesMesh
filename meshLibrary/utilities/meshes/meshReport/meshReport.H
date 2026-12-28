/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Description
    What is left to say about a finished mesh: whether it is the whole part,
    where it stops short of the surface, which faces OpenFOAM will complain
    about, and what helps.

SourceFiles
    meshReport.C

\*---------------------------------------------------------------------------*/

#ifndef meshReport_H
#define meshReport_H

#include "polyMeshGen.H"
#include "triSurf.H"
#include "dictionary.H"

namespace Foam
{

//- write all of it to the log. The mesh is as it will be written. Only
//- cartesianMesh can keep the cells that cut the surface
void reportMesh
(
    const polyMeshGen& mesh,
    const triSurf& surface,
    const dictionary& meshDict,
    const bool canKeepCutCells
);

} // End namespace Foam

#endif

// ************************************************************************* //
