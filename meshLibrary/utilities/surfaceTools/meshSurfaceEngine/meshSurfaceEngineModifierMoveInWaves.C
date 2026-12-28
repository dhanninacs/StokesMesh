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
    Moves many boundary vertices, each judged against the mesh as the moves
    before it left it, on all threads

\*---------------------------------------------------------------------------*/

#include "meshSurfaceEngineModifier.H"
#include "polyMeshGenAddressing.H"
#include "VRWGraph.H"

# ifdef USE_OMP
#include <omp.h>
# endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void meshSurfaceEngineModifier::orderInWaves
(
    const labelLongList& vertices,
    labelList& inWaves,
    labelList& startOfWave
) const
{
    const labelList& bPoints = surfaceEngine_.boundaryPoints();
    const VRWGraph& pointCells =
        surfaceEngine_.mesh_.addressingData().pointCells();

    //- A move sees only the points of its own cells. It has to wait for the
    //- moves before it that touch one of these, and for no others, so it goes
    //- into the wave after the last of them. No two moves in a wave share a
    //- cell, and the result is the one of making them all in turn.
    labelList lastWaveOfCell(surfaceEngine_.mesh_.cells().size(), -1);
    labelList waveOf(vertices.size(), 0);
    label nWaves(0);

    forAll(vertices, i)
    {
        const label bpI = vertices[i];

        //- has no cells, so it can go at any time
        if( bpI < 0 || bpI >= bPoints.size() )
            continue;

        const label pointI = bPoints[bpI];
        if( pointI < 0 || pointI >= pointCells.size() )
            continue;

        label wave(-1);
        forAllRow(pointCells, pointI, pcI)
            wave = Foam::max(wave, lastWaveOfCell[pointCells(pointI, pcI)]);
        ++wave;
        forAllRow(pointCells, pointI, pcI)
            lastWaveOfCell[pointCells(pointI, pcI)] = wave;

        waveOf[i] = wave;
        nWaves = Foam::max(nWaves, wave + 1);
    }

    nWaves = Foam::max(nWaves, label(1));

    startOfWave.setSize(nWaves+1);
    startOfWave = 0;
    forAll(waveOf, i)
        ++startOfWave[waveOf[i]+1];
    for(label waveI=0; waveI<nWaves; ++waveI)
        startOfWave[waveI+1] += startOfWave[waveI];

    inWaves.setSize(vertices.size());
    {
        labelList next(startOfWave);
        forAll(waveOf, i)
            inWaves[next[waveOf[i]]++] = i;
    }
}

meshSurfaceEngineModifier::movesMade
meshSurfaceEngineModifier::moveVerticesKeepingVolumes
(
    const labelLongList& vertices,
    const pointField& candidates,
    boolList& accepted
)
{
    movesMade made;

    const label nMoves = vertices.size();
    accepted.setSize(nMoves);
    accepted = false;

    if( nMoves == 0 )
        return made;

    //- built here, as the threads below must not
    surfaceEngine_.boundaryPoints();
    surfaceEngine_.mesh_.addressingData().pointCells();
    surfaceEngine_.mesh_.owner();

    labelList inWaves, startOfWave;
    orderInWaves(vertices, inWaves, startOfWave);
    const label nWaves = startOfWave.size() - 1;

    label nTouchingBad(0);
    scalar minRatio(GREAT);

    # ifdef USE_OMP
    # pragma omp parallel if( nMoves > 1000 ) \
        reduction(+ : nTouchingBad) reduction(min : minRatio)
    # endif
    for(label waveI=0; waveI<nWaves; ++waveI)
    {
        //- the end of the loop below holds every thread until the wave is done
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for(label k=startOfWave[waveI]; k<startOfWave[waveI+1]; ++k)
        {
            const label i = inWaves[k];

            bool touchesBad(false);
            scalar ratio(GREAT);

            const bool keeps =
                candidatePreservesPositiveCellVolumes
                (
                    vertices[i],
                    candidates[i],
                    touchesBad,
                    ratio
                );

            if( touchesBad )
                ++nTouchingBad;

            if( !keeps )
                continue;

            moveBoundaryVertexNoUpdate(vertices[i], candidates[i]);
            accepted[i] = true;
            minRatio = Foam::min(minRatio, ratio);
        }
    }

    made.nCandidates = nMoves;
    forAll(accepted, i)
        if( accepted[i] )
            ++made.nAccepted;
    made.nTouchingBad = nTouchingBad;
    made.minRatio = minRatio < GREAT ? minRatio : scalar(-1);

    return made;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
