/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Description
    Writes how many of the layers asked for each patch received, counted on
    the wall faces the layers were made on.

\*---------------------------------------------------------------------------*/

#ifndef layerCoverage_H
#define layerCoverage_H

#include "polyMeshGen.H"
#include "PstreamReduceOps.H"

#include <map>

namespace Foam
{

inline void reportLayerCoverage
(
    const polyMeshGen& mesh,
    const labelList& facePatch,
    const labelList& nLayersAtBndFace,
    const std::map<word, label>& nLayersForPatch,
    const label globalNumLayers,
    const label nCellsAdded
)
{
    const PtrList<boundaryPatch>& patches = mesh.boundaries();

    labelList nFaces(patches.size(), 0);
    labelList nFull(patches.size(), 0);
    labelList nLayered(patches.size(), 0);
    labelList nLayers(patches.size(), 0);
    label nExpected(0);

    labelList wanted(patches.size(), globalNumLayers);
    forAll(patches, patchI)
    {
        const std::map<word, label>::const_iterator it =
            nLayersForPatch.find(patches[patchI].patchName());
        if( it != nLayersForPatch.end() )
            wanted[patchI] = it->second;
    }

    forAll(facePatch, bfI)
    {
        const label patchI = facePatch[bfI];
        const label n =
            bfI < nLayersAtBndFace.size() ? nLayersAtBndFace[bfI] : 0;

        nExpected += Foam::max(n - 1, 0);

        if( patchI < 0 || patchI >= patches.size() )
            continue;

        ++nFaces[patchI];
        nLayers[patchI] += Foam::max(n, 0);
        if( n >= 2 )
            ++nLayered[patchI];
        if( n >= wanted[patchI] )
            ++nFull[patchI];
    }

    reduce(nExpected, sumOp<label>());

    Info << "Boundary layer coverage, by faces:" << endl;
    forAll(patches, patchI)
    {
        const label total = returnReduce(nFaces[patchI], sumOp<label>());
        if( wanted[patchI] < 2 || total == 0 )
            continue;

        const label full = returnReduce(nFull[patchI], sumOp<label>());
        const label some = returnReduce(nLayered[patchI], sumOp<label>());
        const label layers = returnReduce(nLayers[patchI], sumOp<label>());

        Info << "    " << patches[patchI].patchName()
             << ": asked " << wanted[patchI]
             << ", mean " << scalar(layers) / total
             << ", all layers on " << 100.0 * full / total << " %"
             << ", at least two on " << 100.0 * some / total << " %"
             << " of " << total << " faces" << endl;
    }

    const label nAdded = returnReduce(nCellsAdded, sumOp<label>());
    if( nAdded != nExpected )
        Info << "    (" << nAdded << " cells were added where these figures"
             << " give " << nExpected << ")" << endl;
}

} // End namespace Foam

#endif

// ************************************************************************* //
