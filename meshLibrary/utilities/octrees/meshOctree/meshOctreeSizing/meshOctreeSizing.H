/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::meshOctreeSizing

Description
    Chooses cell sizes at the surface from its shape. In meshDict:

        automaticSizing
        {
            minCellSize          0.001; // required, no cell gets smaller
            curvatureAngle       15;    // degrees the wall may turn per cell
            cellsAcrossGaps      4;     // cells between facing walls
            cellsBetweenParts    6;     // the same where the walls belong to
                                        // separate closed parts
            largestGap           0.05;  // wider gaps are left alone
            stickyDistance       1e-5;  // narrower ones count as closed
            cellsPerTriangleEdge 1;     // follow the size of the triangles
            cellsBetweenLevels   2;     // rows of each size before the next
            sizesFrom            "sizes"; // file of (x y z size) entries

            patches
            {
                "fin.*" { cellsAcrossGaps 8; }
                inlet   { fixedSize yes; }  // only sizes set by hand count
            }
        }

SourceFiles
    meshOctreeSizing.C

\*---------------------------------------------------------------------------*/

#ifndef meshOctreeSizing_H
#define meshOctreeSizing_H

#include "meshOctree.H"
#include "surfaceRays.H"
#include "dictionary.H"
#include "autoPtr.H"

namespace Foam
{

class meshOctreeSizing
{
    struct rules
    {
        scalar minCellSize, angle, gapCells, partCells, largestGap, sticky;
        scalar triangleCells, rows;
        bool fixed;

        rules();
        void read(const dictionary& dict);
    };

    meshOctree& octree_;
    const triSurf& surface_;
    surfaceRays rays_;
    List<rules> rules_;
    bool hexRefinement_;

    //- how sharply the surface bends at each triangle, one over radius
    scalarField bend_;
    //- shortest useful edge of each triangle
    scalarField edge_;
    //- unit normals pointing into the volume that is meshed
    vectorField inwards_;
    //- which connected piece of surface each triangle belongs to
    labelList part_;
    //- points with a size asked for
    pointField sizeAt_;
    scalarField sizeThere_;

    void findBends();
    void findInwards();
    void findParts();

    //- cell size wanted on a triangle near a point, and how far into the
    //- volume it is to be kept
    scalar wanted(const label triI, const point& near, scalar& depth) const;

    //- run one kind of refinement until nothing changes
    template<class Wanted>
    label refine(const Wanted& wantedInLeaf, const word& what);


public:

    meshOctreeSizing
    (
        meshOctree& octree,
        const dictionary& dict,
        const scalar scaling,
        const bool hexRefinement
    );

    void refine();
};

} // End namespace Foam

#endif

// ************************************************************************* //
