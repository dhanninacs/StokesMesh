/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "layerRoom.H"
#include "polyMeshGenAddressing.H"
#include "polyMeshGenModifier.H"
#include "helperFunctions.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Rows of points above the layers that share the movement
static const label nRowsAbove = 8;

// How often the movement is taken back a little where it does harm
static const label nRounds = 30;

// How many times their size the cells above may be moved
static const scalar mostSizes = 2.0;

// A little less than checkMesh calls too much, for the angle in degrees and
// the skewness
static const scalar largestAngle = 68.0;
static const scalar largestSkewness = 3.0;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void layerRoom::findRow()
{
    const faceListPMG& faces = mesh_.faces();
    const labelList& owner = mesh_.owner();

    isStart_.setSize(mesh_.points().size());
    isStart_ = false;
    forAll(edges_, edgeI)
        if( wanted_[edgeI] > 0 )
            isStart_[edges_[edgeI].start()] = true;

    inRow_.setSize(mesh_.cells().size());
    inRow_ = false;
    for(label faceI=mesh_.nInternalFaces();faceI<faces.size();++faceI)
    {
        bool all(true);
        forAll(faces[faceI], pI)
            all = all && isStart_[faces[faceI][pI]];
        if( all )
            inRow_[owner[faceI]] = true;
    }
}

void layerRoom::findBoundary(const bool holdWalls)
{
    const faceListPMG& faces = mesh_.faces();
    const pointFieldPMG& points = mesh_.points();
    const PtrList<boundaryPatch>& boundaries = mesh_.boundaries();

    // Normals closer than this are one flat surface
    const scalar same = 1.0 - 1e-5;

    across_.setSize(points.size());
    fixed_.setSize(points.size());
    fixed_ = false;
    onBoundary_.setSize(points.size());
    onBoundary_ = false;
    labelList lastPatch(points.size(), -1), nPatches(points.size(), 0);

    forAll(boundaries, patchI)
    {
        const label start = boundaries[patchI].patchStart();
        const label end = start + boundaries[patchI].patchSize();
        const bool hold = holdWalls && boundaries[patchI].patchType() == "wall";

        for(label faceI=start;faceI<end;++faceI)
        {
            const face& f = faces[faceI];
            vector n = f.area(static_cast<const pointField&>(points));
            n /= mag(n) + VSMALL;

            forAll(f, pI)
            {
                const label pointI = f[pI];
                onBoundary_[pointI] = true;
                if( hold )
                    fixed_[pointI] = true;
                if( lastPatch[pointI] != patchI )
                {
                    lastPatch[pointI] = patchI;
                    ++nPatches[pointI];
                }

                DynList<vector, 2>& normals = across_[pointI];
                bool known(false);
                forAll(normals, i)
                    known = known || (normals[i] & n) > same;
                if( known )
                    continue;
                if( normals.size() == 2 )
                    fixed_[pointI] = true;
                else
                    normals.append(n);
            }
        }
    }

    // A border between two patches in one plane has to stay
    forAll(fixed_, pointI)
        if( nPatches[pointI] > across_[pointI].size() )
            fixed_[pointI] = true;
}

void layerRoom::limitToCells()
{
    const VRWGraph& pointPoints = mesh_.addressingData().pointPoints();
    const pointFieldPMG& points = mesh_.points();

    // The cells above can only give so much: a few times their own size
    forAll(moving_, i)
    {
        const label pointI = moving_[i];
        scalar missing(0);
        forAllRow(edgesTo_, pointI, j)
        {
            const label edgeI = edgesTo_(pointI, j);
            missing = Foam::max
            (
                missing,
                wanted_[edgeI] - edges_[edgeI].mag(points)
            );
        }

        scalar size(0);
        label n(0);
        forAllRow(pointPoints, pointI, j)
        {
            const label other = pointPoints(pointI, j);
            if( edgesTo_.sizeOfRow(other) || isStart_[other] )
                continue;
            size += mag(points[other] - points[pointI]);
            ++n;
        }
        if( n && missing > mostSizes*size/n )
            share_[pointI] = mostSizes*size/(n*missing);
    }
}

void layerRoom::findMoving()
{
    const VRWGraph& pointPoints = mesh_.addressingData().pointPoints();
    const VRWGraph& pointFaces = mesh_.addressingData().pointFaces();
    const pointFieldPMG& points = mesh_.points();

    nearest_.setSize(points.size());
    nearest_ = -1;

    forAll(edges_, edgeI)
    {
        const edge& e = edges_[edgeI];
        if
        (
            wanted_[edgeI] > 1.001*e.mag(points)
         && nearest_[e.end()] < 0
        )
        {
            nearest_[e.end()] = e.end();
            moving_.append(e.end());
        }
    }

    limitToCells();

    label from(0);
    for(label rowI=0;rowI<nRowsAbove;++rowI)
    {
        const label end = moving_.size();
        for(;from<end;++from)
        {
            const label pointI = moving_[from];
            forAllRow(pointPoints, pointI, i)
            {
                const label other = pointPoints(pointI, i);
                if( nearest_[other] >= 0 )
                    continue;
                nearest_[other] = nearest_[pointI];
                moving_.append(other);
            }
        }
    }

    changed_.setSize(mesh_.faces().size());
    changed_ = false;
    forAll(moving_, i)
        forAllRow(pointFaces, moving_[i], pfI)
            changed_[pointFaces(moving_[i], pfI)] = true;

    // The centre of a cell depends on all its faces
    const cellListPMG& cells = mesh_.cells();
    const boolList touched(changed_);
    forAll(cells, cellI)
    {
        const cell& c = cells[cellI];
        bool any(false);
        forAll(c, fI)
            any = any || touched[c[fI]];
        if( any )
            forAll(c, fI)
                changed_[c[fI]] = true;
    }
}

vector layerRoom::allowed(const label pointI, vector v) const
{
    if( fixed_[pointI] )
        return vector::zero;

    const DynList<vector, 2>& normals = across_[pointI];
    if( normals.size() == 1 )
        return v - (v & normals[0])*normals[0];
    if( normals.size() == 2 )
    {
        const vector along = normals[0] ^ normals[1];
        return (v & along)*along/(magSqr(along) + VSMALL);
    }
    return v;
}

vector layerRoom::moveOfEnd(const label pointI, const vector& mean) const
{
    // Move with the wall point and away from it by what is missing. A point
    // where walls meet ends an edge for each of them
    const label n = edgesTo_.sizeOfRow(pointI);
    vector v(vector::zero);
    forAllRow(edgesTo_, pointI, i)
        v += move_[edges_[edgesTo_(pointI, i)].start()]/n;

    for(label roundI=0;roundI<(n > 1 ? 10 : 1);++roundI)
        forAllRow(edgesTo_, pointI, i)
        {
            const label edgeI = edgesTo_(pointI, i);
            const edge& e = edges_[edgeI];
            vector dir = before_[e.end()] - before_[e.start()];
            const scalar length = mag(dir);
            dir /= length + VSMALL;
            const scalar missing =
                share_[pointI]*Foam::max(wanted_[edgeI] - length, 0.0);
            v += (missing - ((v - move_[e.start()]) & dir))*dir;
        }

    return allowed(pointI, v);
}

void layerRoom::spread()
{
    const VRWGraph& pointPoints = mesh_.addressingData().pointPoints();
    vectorField next(moving_.size());

    for(label roundI=0;roundI<40;++roundI)
    {
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 500)
        # endif
        forAll(moving_, i)
        {
            const label pointI = moving_[i];
            vector sum(vector::zero);
            scalar weight(0);
            forAllRow(pointPoints, pointI, ppI)
            {
                const label other = pointPoints(pointI, ppI);

                // Surface points follow the surface, not the row above them
                if( onBoundary_[pointI] && !onBoundary_[other] )
                    continue;
                const scalar w =
                    1.0/(mag(before_[other] - before_[pointI]) + VSMALL);
                sum += w*move_[other];
                weight += w;
            }
            sum /= weight + VSMALL;
            next[i] =
                edgesTo_.sizeOfRow(pointI)
              ? moveOfEnd(pointI, sum)
              : share_[pointI]*allowed(pointI, sum);
        }

        # ifdef USE_OMP
        # pragma omp parallel for schedule(static)
        # endif
        forAll(moving_, i)
            move_[moving_[i]] = next[i];
    }
}

void layerRoom::apply()
{
    pointFieldPMG& points = polyMeshGenModifier(mesh_).pointsAccess();

    # ifdef USE_OMP
    # pragma omp parallel for schedule(static)
    # endif
    forAll(moving_, i)
        points[moving_[i]] = before_[moving_[i]] + move_[moving_[i]];

    const_cast<polyMeshGenAddressing&>
    (
        mesh_.addressingData()
    ).updateGeometry(changed_);
}

bool layerRoom::splitsBadly(const label faceI) const
{
    const pointFieldPMG& points = mesh_.points();
    const face& f = mesh_.faces()[faceI];
    const label n = f.size();

    pointField start(n), whole(n);
    forAll(f, pI)
    {
        label found(-1);
        forAllRow(edgesFrom_, f[pI], i)
        {
            const label edgeI = edgesFrom_(f[pI], i);
            if( help::positionOfEdgeInFace(edges_[edgeI], f) < 0 )
                found = edgeI;
        }
        if( found < 0 )
            return false;
        start[pI] = points[f[pI]];
        whole[pI] = edges_[found].vec(points);
    }

    face ring(n), side(4);
    forAll(ring, pI)
        ring[pI] = pI;
    forAll(side, pI)
        side[pI] = pI;

    // The layers at the wall and at the top, about as thick as they get
    for(label endI=0;endI<2;++endI)
    {
        const pointField low(start + (endI ? 0.8 : 0.0)*whole);
        const pointField high(start + (endI ? 1.0 : 0.1)*whole);
        const point middle = 0.5*(ring.centre(low) + ring.centre(high));

        for(label i=0;i<n+2;++i)
        {
            vector area, out;
            if( i < n )
            {
                pointField q(4);
                q[0] = low[i];
                q[1] = high[i];
                q[2] = high[(i + 1)%n];
                q[3] = low[(i + 1)%n];
                area = side.area(q);
                out = side.centre(q) - middle;
            }
            else
            {
                const pointField& q = i == n ? low : high;
                area = (i == n ? 1.0 : -1.0)*ring.area(q);
                out = ring.centre(q) - middle;
            }
            if( (area & out) <= 0.05*mag(area)*mag(out) )
                return true;
        }
    }

    return false;
}

scalarField layerRoom::faults() const
{
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const vectorField& faceCentres = mesh_.addressingData().faceCentres();
    const vectorField& faceAreas = mesh_.addressingData().faceAreas();
    const vectorField& cellCentres = mesh_.addressingData().cellCentres();
    const faceListPMG& faces = mesh_.faces();
    const pointFieldPMG& points = mesh_.points();
    const label nInternal = mesh_.nInternalFaces();

    scalarField result(faceCentres.size(), 0.0);

    # ifdef USE_OMP
    # pragma omp parallel for schedule(static)
    # endif
    forAll(result, faceI)
    {
        if( !changed_[faceI] )
            continue;

        const vector& s = faceAreas[faceI];
        const point& c = faceCentres[faceI];
        const label own = owner[faceI];
        point a = cellCentres[own];

        // Inside out
        if( (s & (c - a)) <= VSMALL )
        {
            result[faceI] = GREAT;
            continue;
        }
        if( faceI >= nInternal )
        {
            if( inRow_[own] && splitsBadly(faceI) )
                result[faceI] = GREAT;
            continue;
        }

        const label nei = neighbour[faceI];
        point b = cellCentres[nei];
        if( (s & (b - c)) <= VSMALL )
        {
            result[faceI] = GREAT;
            continue;
        }

        // The cell next to the top of the row will be a thin one
        if( inRow_[own] && !inRow_[nei] )
            a = c + 0.1*(a - c);
        else if( inRow_[nei] && !inRow_[own] )
            b = c + 0.1*(b - c);

        const vector d = b - a;
        const scalar along = s & d;
        if( along <= VSMALL )
        {
            result[faceI] = GREAT;
            continue;
        }
        const scalar angle =
            Foam::acos(Foam::min(1.0, along/(mag(s)*mag(d) + VSMALL)))
           *180.0/constant::mathematical::pi;
        const vector off = (c - a) - ((s & (c - a))/along)*d;
        const vector way = off/(mag(off) + VSMALL);
        scalar reach = 0.2*mag(d);
        const face& f = faces[faceI];
        forAll(f, pI)
            reach = Foam::max(reach, mag(way & (points[f[pI]] - c)));

        result[faceI] = Foam::max
        (
            angle/largestAngle,
            mag(off)/(reach + VSMALL)/largestSkewness
        );
    }

    return result;
}

void layerRoom::grow
(
    labelLongList& found,
    const label nRings,
    const bool onlyEnds
) const
{
    const VRWGraph& pointPoints = mesh_.addressingData().pointPoints();

    boolList marked(share_.size(), false);
    forAll(found, i)
        marked[found[i]] = true;

    label from(0);
    for(label ringI=0;ringI<nRings;++ringI)
    {
        const label end = found.size();
        for(;from<end;++from)
        {
            const label pointI = found[from];
            forAllRow(pointPoints, pointI, i)
            {
                const label other = pointPoints(pointI, i);
                if
                (
                    marked[other] || nearest_[other] < 0
                 || (onlyEnds && !edgesTo_.sizeOfRow(other))
                )
                    continue;
                marked[other] = true;
                found.append(other);
            }
        }
    }
}

void layerRoom::holdBack(const labelLongList& bad, const label round)
{
    const VRWGraph& pointPoints = mesh_.addressingData().pointPoints();
    const faceListPMG& faces = mesh_.faces();
    const cellListPMG& cells = mesh_.cells();

    // The points of the cells on both sides, and the ends that move them
    labelLongList near, ends;
    boolList isNear(share_.size(), false), isEnd(share_.size(), false);
    forAll(bad, i)
        for(label sideI=0;sideI<2;++sideI)
        {
            const label cellI =
                sideI ? mesh_.neighbour()[bad[i]] : mesh_.owner()[bad[i]];
            if( cellI < 0 )
                continue;
            forAll(cells[cellI], fI)
            {
                const face& f = faces[cells[cellI][fI]];
                forAll(f, pI)
                {
                    const label end = nearest_[f[pI]];
                    if( end < 0 || isNear[f[pI]] )
                        continue;
                    isNear[f[pI]] = true;
                    near.append(f[pI]);
                    if( !isEnd[end] )
                    {
                        isEnd[end] = true;
                        ends.append(end);
                    }
                }
            }
        }

    // First the row grows less, over a wider part each time. Then the points
    // above it are held as well, and at last nothing moves near these faces
    const auto lower = [&](const label pointI)
    {
        scalar& share = share_[pointI];
        share = share > 0.1 ? 0.6*share : 0.0;
    };

    grow(ends, round/5, true);
    forAll(ends, i)
        lower(ends[i]);

    if( round > 8 )
        forAll(near, i)
            if( !edgesTo_.sizeOfRow(near[i]) )
                lower(near[i]);

    if( round >= nRounds/2 )
    {
        grow(near, round - nRounds/2, false);
        forAll(near, i)
            share_[near[i]] = 0.0;
    }

    // No jumps in the height of the row
    for(label pass=0;pass<4;++pass)
        forAll(moving_, i)
        {
            const label pointI = moving_[i];
            if( !edgesTo_.sizeOfRow(pointI) )
                continue;
            forAllRow(pointPoints, pointI, ppI)
            {
                const label other = pointPoints(pointI, ppI);
                if( edgesTo_.sizeOfRow(other) )
                    share_[pointI] =
                        Foam::min(share_[pointI], share_[other] + 0.25);
            }
        }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

layerRoom::layerRoom
(
    polyMeshGen& mesh,
    const edgeLongList& edges,
    const scalarField& wanted,
    const bool holdWalls
)
:
    mesh_(mesh),
    edges_(edges),
    wanted_(wanted),
    edgesTo_(mesh.points().size()),
    edgesFrom_(mesh.points().size()),
    share_(mesh.points().size(), 1.0),
    before_(mesh.points().size()),
    move_(mesh.points().size(), vector::zero)
{
    forAll(before_, pointI)
        before_[pointI] = mesh_.points()[pointI];
    forAll(edges_, edgeI)
        if( wanted_[edgeI] > 0 )
        {
            edgesTo_.append(edges_[edgeI].end(), edgeI);
            edgesFrom_.append(edges_[edgeI].start(), edgeI);
        }

    findRow();
    findBoundary(holdWalls);
    findMoving();
}

void layerRoom::make()
{
    if( !moving_.size() )
        return;

    const scalarField old(faults());

    for(label roundI=0;roundI<=nRounds;++roundI)
    {
        spread();
        apply();

        const scalarField now(faults());
        labelLongList bad;
        forAll(now, faceI)
            if( now[faceI] > Foam::max(1.0, 1.02*old[faceI]) )
                bad.append(faceI);

        if( !bad.size() )
            return;
        if( roundI == nRounds )
            break;

        holdBack(bad, roundI);
    }

    Info << "No room could be made for the layers" << endl;
    move_ = vector::zero;
    apply();
}

} // End namespace Foam

// ************************************************************************* //
