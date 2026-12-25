/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Description
    Compares the volume of the finished mesh with that inside the surface. A
    passage narrower than a cell can cut a part in two, and only one piece is
    kept; the mesh is sound, but it is not the part that was asked for.

\*---------------------------------------------------------------------------*/

#ifndef volumeReport_H
#define volumeReport_H

#include "polyMeshGen.H"
#include "polyMeshGenAddressing.H"
#include "triSurf.H"
#include "PstreamReduceOps.H"

namespace Foam
{

inline void reportVolume(const polyMeshGen& mesh, const triSurf& surface)
{
    // Only a closed surface whose triangles all face the same way has a volume
    const pointField& points = surface.points();
    const VRWGraph& edgeFacets = surface.edgeFacets();
    const edgeLongList& edges = surface.edges();
    forAll(edgeFacets, eI)
    {
        if( edgeFacets.sizeOfRow(eI) != 2 )
            return;
        label forwards(0);
        for(label i=0;i<2;++i)
        {
            const labelledTri& t = surface[edgeFacets(eI, i)];
            for(label j=0;j<3;++j)
                if( t[j] == edges[eI][0] && t[(j+1)%3] == edges[eI][1] )
                    ++forwards;
        }
        if( forwards != 1 )
            return;
    }

    scalar inside(0);
    forAll(surface, triI)
    {
        const labelledTri& t = surface[triI];
        inside += (points[t[0]] & (points[t[1]] ^ points[t[2]]))/6.0;
    }
    inside = mag(inside);
    if( inside < VSMALL )
        return;

    const scalar filled =
        returnReduce(sum(mesh.addressingData().cellVolumes()), sumOp<scalar>());
    const scalar percent = 100.0*filled/inside;

    Info << "The mesh fills " << percent << " % of the volume inside the "
         << "surface" << endl;
    if( percent < 90 || percent > 110 )
    {
        WarningInFunction
            << "The mesh is not the whole part. Use smaller cells, "
            << "cellsAcrossGaps in automaticSizing, or "
            << "keepCellsIntersectingBoundary" << endl;
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
