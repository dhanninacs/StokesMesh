/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "surfaceRays.H"
#include "helperFunctions.H"

#include <algorithm>

namespace Foam
{

surfaceRays::surfaceRays(const triSurf& surface)
:
    surface_(surface),
    order_(surface.size()),
    nodes_(),
    span_(0)
{
    const pointField& points = surface.points();
    pointField centres(surface.size());
    forAll(surface, triI)
    {
        order_[triI] = triI;
        const labelledTri& t = surface[triI];
        centres[triI] = (points[t[0]] + points[t[1]] + points[t[2]])/3.0;
    }

    node root;
    root.low = root.high = vector::zero;
    root.first = 0;
    root.size = surface.size();
    nodes_.append(root);
    split(0, centres);
    span_ = mag(nodes_[0].high - nodes_[0].low);
}

void surfaceRays::split(const label nodeI, const pointField& centres)
{
    const pointField& points = surface_.points();
    const label first = nodes_[nodeI].first, size = nodes_[nodeI].size;

    point low(VGREAT, VGREAT, VGREAT), high(-VGREAT, -VGREAT, -VGREAT);
    point cLow(low), cHigh(high);
    for(label i=first;i<first+size;++i)
    {
        const labelledTri& t = surface_[order_[i]];
        forAll(t, pI)
        {
            low = min(low, points[t[pI]]);
            high = max(high, points[t[pI]]);
        }
        cLow = min(cLow, centres[order_[i]]);
        cHigh = max(cHigh, centres[order_[i]]);
    }
    nodes_[nodeI].low = low;
    nodes_[nodeI].high = high;

    if( size <= 6 )
        return;

    const vector d = cHigh - cLow;
    const direction axis =
        d.x() >= d.y() && d.x() >= d.z() ? 0 : (d.y() >= d.z() ? 1 : 2);
    if( d[axis] < VSMALL )
        return;

    // Ties are settled by number, so the tree is the same every time
    const label half = size/2;
    std::nth_element
    (
        order_.begin() + first,
        order_.begin() + first + half,
        order_.begin() + first + size,
        [&](const label a, const label b)
        {
            const scalar x = centres[a][axis], y = centres[b][axis];
            return x < y || (x == y && a < b);
        }
    );

    const label left = nodes_.size();
    node child;
    child.low = child.high = vector::zero;
    child.first = first;
    child.size = half;
    nodes_.append(child);
    child.first = first + half;
    child.size = size - half;
    nodes_.append(child);
    nodes_[nodeI].first = left;
    nodes_[nodeI].size = 0;

    split(left, centres);
    split(left + 1, centres);
}

bool surfaceRays::meets
(
    const node& n,
    const point& from,
    const vector& inverse,
    const scalar limit
)
{
    scalar enter(-VGREAT), leave(limit);
    for(direction i=0;i<3;++i)
    {
        const scalar a = (n.low[i] - from[i])*inverse[i];
        const scalar b = (n.high[i] - from[i])*inverse[i];
        enter = Foam::max(enter, Foam::min(a, b));
        leave = Foam::min(leave, Foam::max(a, b));
    }
    return leave >= 0 && enter <= leave*(1 + 1e-12) + VSMALL;
}

scalar surfaceRays::toTriangle
(
    const label triI,
    const point& from,
    const vector& direction
) const
{
    // Moller and Trumbore, Journal of Graphics Tools 2 (1997) 21
    const pointField& points = surface_.points();
    const labelledTri& t = surface_[triI];
    const vector a = points[t[1]] - points[t[0]];
    const vector b = points[t[2]] - points[t[0]];
    const vector h = direction ^ b;
    const scalar det = a & h;
    if( mag(det) <= 1e-14*mag(a)*mag(b) )
        return -1;
    const vector s = (from - points[t[0]])/det;
    const scalar u = s & h;
    if( u < 0 || u > 1 )
        return -1;
    const vector q = s ^ a;
    const scalar v = direction & q;
    if( v < 0 || u + v > 1 )
        return -1;
    return b & q;
}

namespace
{
    inline vector inverseOf(const vector& d)
    {
        vector i;
        for(direction c=0;c<3;++c)
            i[c] = 1.0/(mag(d[c]) > 1e-300 ? d[c] : 1e-300);
        return i;
    }
}

surfaceRays::hit surfaceRays::first
(
    const point& from,
    const vector& direction,
    const scalar nearest,
    const scalar furthest
) const
{
    hit best;
    best.distance = furthest;
    const vector inverse = inverseOf(direction);

    DynList<label, 128> todo;
    todo.append(0);
    while( todo.size() )
    {
        const node& n = nodes_[todo.removeLastElement()];
        if( !meets(n, from, inverse, best.distance) )
            continue;
        if( n.size == 0 )
        {
            todo.append(n.first + 1);
            todo.append(n.first);
            continue;
        }
        for(label i=n.first;i<n.first+n.size;++i)
        {
            const scalar d = toTriangle(order_[i], from, direction);
            if
            (
                d > nearest
             && (
                    d < best.distance
                 || (d == best.distance && order_[i] < best.triangle)
                )
            )
            {
                best.distance = d;
                best.triangle = order_[i];
            }
        }
    }
    return best;
}

label surfaceRays::crossings
(
    const point& from,
    const vector& direction,
    const scalar nearest
) const
{
    label n(0);
    const vector inverse = inverseOf(direction);
    DynList<label, 128> todo;
    todo.append(0);
    while( todo.size() )
    {
        const node& nd = nodes_[todo.removeLastElement()];
        if( !meets(nd, from, inverse, VGREAT) )
            continue;
        if( nd.size == 0 )
        {
            todo.append(nd.first + 1);
            todo.append(nd.first);
            continue;
        }
        for(label i=nd.first;i<nd.first+nd.size;++i)
            if( toTriangle(order_[i], from, direction) > nearest )
                ++n;
    }
    return n;
}

bool surfaceRays::inside(const point& p) const
{
    // Directions that no drawing is likely to be lined up with
    static const vector lines[3] =
    {
        vector(0.5377, 0.6893, 0.4856),
        vector(-0.6131, 0.3517, 0.7074),
        vector(0.2389, -0.8451, 0.4783)
    };
    label votes(0);
    for(label i=0;i<3;++i)
        votes += crossings(p, lines[i]/mag(lines[i])) % 2;
    return votes >= 2;
}

surfaceRays::hit surfaceRays::nearest
(
    const point& p,
    const scalar within,
    point& where
) const
{
    hit best;
    best.distance = within;
    DynList<label, 128> todo;
    todo.append(0);
    while( todo.size() )
    {
        const node& n = nodes_[todo.removeLastElement()];
        const vector out = max(max(n.low - p, p - n.high), vector::zero);
        if( mag(out) > best.distance )
            continue;
        if( n.size == 0 )
        {
            todo.append(n.first + 1);
            todo.append(n.first);
            continue;
        }
        for(label i=n.first;i<n.first+n.size;++i)
        {
            const point q =
                help::nearestPointOnTheTriangle(order_[i], surface_, p);
            const scalar d = mag(q - p);
            if
            (
                d < best.distance
             || (d == best.distance && order_[i] < best.triangle)
            )
            {
                best.distance = d;
                best.triangle = order_[i];
                where = q;
            }
        }
    }
    return best;
}

} // End namespace Foam

// ************************************************************************* //
