/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::surfaceRays

Description
    Follows straight lines through a triangulated surface: what they hit, how
    far away, and whether a point is inside. The triangles are kept in a tree
    of boxes, split at the middle of their longest side.

    Reading is safe from several threads at once.

SourceFiles
    surfaceRays.C

\*---------------------------------------------------------------------------*/

#ifndef surfaceRays_H
#define surfaceRays_H

#include "triSurf.H"
#include "boundBox.H"
#include "DynamicList.H"

namespace Foam
{

class surfaceRays
{
public:

    struct hit
    {
        label triangle;
        scalar distance;

        hit() : triangle(-1), distance(VGREAT) {}
        bool found() const { return triangle >= 0; }
    };


private:

    struct node
    {
        point low, high;
        //- first child, or first triangle of a leaf
        label first;
        //- number of triangles, zero for a node with children
        label size;
    };

    const triSurf& surface_;
    labelList order_;
    DynamicList<node> nodes_;
    scalar span_;

    void split(const label nodeI, const pointField& centres);

    static bool meets
    (
        const node& n,
        const point& from,
        const vector& inverse,
        const scalar limit
    );

    //- distance along the line to a triangle, negative when it is missed
    scalar toTriangle
    (
        const label triI,
        const point& from,
        const vector& direction
    ) const;


public:

    explicit surfaceRays(const triSurf& surface);

    //- length of the diagonal of the box around the surface
    scalar span() const { return span_; }

    //- the nearest triangle further away than nearest. direction has length one
    hit first
    (
        const point& from,
        const vector& direction,
        const scalar nearest,
        const scalar furthest = VGREAT
    ) const;

    //- how many triangles are crossed
    label crossings
    (
        const point& from,
        const vector& direction,
        const scalar nearest = 0
    ) const;

    //- is the point inside the closed surface, by a majority of three lines
    bool inside(const point& p) const;

    //- the nearest point of the surface, if one is within the given distance
    hit nearest(const point& p, const scalar within, point& where) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
