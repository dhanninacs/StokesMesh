/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Description
    What the sets and fields of all processes come to together.

    A mesh check needs every process. When one process makes a choice from its
    own part of the mesh, such as skipping a stage because it has no bad faces,
    the others wait in the next check for ever, or the parts are treated
    differently. Choices like that are made with these, by all processes.

\*---------------------------------------------------------------------------*/

#ifndef helperFunctionsAllProcs_H
#define helperFunctionsAllProcs_H

#include "HashSet.H"
#include "scalarField.H"
#include "PstreamReduceOps.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace help
{

//- number of entries in the sets of all processes
inline label sizeOnAll(const labelHashSet& set)
{
    return returnReduce(label(set.size()), sumOp<label>());
}

//- the largest value on any process, zero when there is none
inline scalar maxOnAll(const scalarField& field)
{
    return returnReduce(field.size() ? max(field) : scalar(0), maxOp<scalar>());
}

} // End namespace help

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
