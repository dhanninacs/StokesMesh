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

\*---------------------------------------------------------------------------*/

#include "meshSurfaceEngineModifier.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "demandDrivenData.H"

#include "labelledPoint.H"
#include "helperFunctionsPar.H"

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

meshSurfaceEngineModifier::meshSurfaceEngineModifier
(
    meshSurfaceEngine& surfaceEngine
)
:
    surfaceEngine_(surfaceEngine)
{}

meshSurfaceEngineModifier::meshSurfaceEngineModifier
(
    const meshSurfaceEngine& surfaceEngine
)
:
    surfaceEngine_(const_cast<meshSurfaceEngine&>(surfaceEngine))
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

meshSurfaceEngineModifier::~meshSurfaceEngineModifier()
{}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

scalar meshSurfaceEngineModifier::rawCellVolumeWithPoint
(
    const label cellI,
    const label movedGlobalPtI,
    const point& candidate,
    const bool substituteCandidate
) const
{
    const polyMeshGen& mesh = surfaceEngine_.mesh_;

    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const cell& c = mesh.cells()[cellI];
    const labelList& owner = mesh.owner();

    // The face areas of a closed cell sum to zero, so the pyramids may stand
    // on any point. One of the cell's own keeps the numbers small, and saves
    // the pass over the cell, and the memory, that its centre would need.
    const point origin = points[faces[c[0]][0]];

    auto at = [&](const label ptI) -> vector
    {
        return
            substituteCandidate && ptI == movedGlobalPtI
          ? vector(candidate - origin)
          : vector(points[ptI] - origin);
    };

    scalar sum(0.0);

    forAll(c, cfI)
    {
        const label faceI = c[cfI];
        const face& f = faces[faceI];
        const label nPoints = f.size();

        scalar pyramid;

        if( nPoints == 3 )
        {
            const vector p0 = at(f[0]), p1 = at(f[1]), p2 = at(f[2]);

            pyramid = 0.5 * (((p1 - p0) ^ (p2 - p0)) & p0);
        }
        else
        {
            vector middle = at(f[0]);
            for(label pI=1;pI<nPoints;++pI)
                middle += at(f[pI]);
            middle /= nPoints;

            vector area(vector::zero), moment(vector::zero);
            scalar size(0.0);

            vector current = at(f[nPoints-1]);
            for(label pI=0;pI<nPoints;++pI)
            {
                const vector next = at(f[pI]);
                const vector n = (next - current) ^ (middle - current);
                const scalar a = mag(n);

                area += n;
                size += a;
                moment += a * (current + next + middle);
                current = next;
            }

            pyramid = 0.5 * (area & moment) / (3.0 * (size + VSMALL));
        }

        sum += owner[faceI] == cellI ? pyramid : -pyramid;
    }

    return sum / 3.0;
}


bool meshSurfaceEngineModifier::candidatePreservesPositiveCellVolumes
(
    const label bpI,
    const point& candidate,
    bool& touchesExistingBad,
    scalar& minPositiveRatio
) const
{
    touchesExistingBad = false;
    minPositiveRatio = GREAT;

    const polyMeshGen& mesh = surfaceEngine_.mesh_;
    const labelList& boundaryPoints =
        surfaceEngine_.boundaryPoints();

    if( bpI < 0 || bpI >= boundaryPoints.size() )
    {
        return false;
    }

    const label globalPtI = boundaryPoints[bpI];

    const VRWGraph& pointCells =
        mesh.addressingData().pointCells();

    if
    (
        globalPtI < 0 ||
        globalPtI >= pointCells.size() ||
        pointCells.sizeOfRow(globalPtI) == 0
    )
    {
        return false;
    }

    forAllRow(pointCells, globalPtI, pcI)
    {
        const label cellI =
            pointCells(globalPtI, pcI);

        const scalar oldVol =
            rawCellVolumeWithPoint
            (
                cellI,
                globalPtI,
                candidate,
                false
            );

        const scalar newVol =
            rawCellVolumeWithPoint
            (
                cellI,
                globalPtI,
                candidate,
                true
            );

        if( oldVol < VSMALL )
        {
            touchesExistingBad = true;
        }

        if
        (
            // Not just positive: a millionth of a cell is only rounding away
            // from inside out
            oldVol >= VSMALL &&
            newVol < Foam::max(1e-6*oldVol, VSMALL)
        )
        {
            return false;
        }

        if
        (
            oldVol >= VSMALL &&
            newVol >= VSMALL
        )
        {
            minPositiveRatio =
                Foam::min
                (
                    minPositiveRatio,
                    newVol/(oldVol + VSMALL)
                );
        }
    }

    return true;
}


label meshSurfaceEngineModifier::topOfLayer(const label bpI) const
{
    const polyMeshGen& mesh = surfaceEngine_.mesh_;
    const faceListPMG& faces = mesh.faces();
    const faceList::subList& bFaces = surfaceEngine_.boundaryFaces();
    const labelList& owners = surfaceEngine_.faceOwners();
    const VRWGraph& pointFaces = surfaceEngine_.pointFaces();
    const label pointI = surfaceEngine_.boundaryPoints()[bpI];

    label topI(-1);
    forAllRow(pointFaces, bpI, pfI)
    {
        const face& f = bFaces[pointFaces(bpI, pfI)];
        const cell& c = mesh.cells()[owners[pointFaces(bpI, pfI)]];
        if( c.size() != f.size() + 2 )
            return -1;

        forAll(c, fI)
        {
            const face& side = faces[c[fI]];
            const label pos = side.which(pointI);
            if( pos < 0 )
                continue;

            const label ends[2] = {side.nextLabel(pos), side.prevLabel(pos)};
            for(label i=0;i<2;++i)
            {
                if( f.which(ends[i]) >= 0 )
                    continue;
                if( side.size() != 4 || (topI >= 0 && topI != ends[i]) )
                    return -1;
                topI = ends[i];
            }
        }
    }

    return
        topI >= 0 && surfaceEngine_.bp()[topI] < 0 ? topI : label(-1);
}

void meshSurfaceEngineModifier::moveInnerVertex
(
    const label pointI,
    const point& newP
)
{
    const_cast<pointFieldPMG&>(surfaceEngine_.mesh_.points())[pointI] = newP;
}

bool meshSurfaceEngineModifier::candidateKeepsFacesGood
(
    const label bpI,
    const point& candidate,
    const label topI,
    const point& top
) const
{
    const polyMeshGen& mesh = surfaceEngine_.mesh_;
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const labelList& owner = mesh.owner();
    const labelList& neighbour = mesh.neighbour();
    const label movedI = surfaceEngine_.boundaryPoints()[bpI];
    const VRWGraph& pointCells = mesh.addressingData().pointCells();
    const point origin = points[movedI];

    //- areas and centres as the mesh check has them, from the point's place
    struct shape { vector area, centre; };
    struct body { scalar volume; vector centre; };

    const auto at = [&](const label pI, const bool moved) -> vector
    {
        if( moved && pI == movedI )
            return candidate - origin;
        return (moved && pI == topI ? top : points[pI]) - origin;
    };

    const auto cornersOf = [&](const face& f, const bool moved)
    {
        DynList<vector> corners;
        forAll(f, pI)
            corners.append(at(f[pI], moved));
        return corners;
    };

    const auto shapeOf = [&](const DynList<vector>& corners)
    {
        vector middle(vector::zero);
        forAll(corners, pI)
            middle += corners[pI];
        middle /= corners.size();

        shape s;
        s.area = s.centre = vector::zero;
        scalar size(0.0);
        forAll(corners, pI)
        {
            const vector& p = corners[pI];
            const vector& q = corners[(pI + 1) % corners.size()];
            const vector n = 0.5 * ((q - p) ^ (middle - p));
            s.area += n;
            size += mag(n);
            s.centre += mag(n) * (p + q + middle) / 3.0;
        }
        s.centre = size > VSMALL ? s.centre / size : middle;
        return s;
    };

    const auto bodyOf = [&](const label cellI, const bool moved)
    {
        const cell& c = mesh.cells()[cellI];
        body b;
        b.volume = 0.0;
        b.centre = vector::zero;
        const vector base = at(faces[c[0]][0], moved);
        forAll(c, fI)
        {
            const shape s = shapeOf(cornersOf(faces[c[fI]], moved));
            const scalar pyramid =
                (owner[c[fI]] == cellI ? 1.0 : -1.0)
              * (s.area & (s.centre - base)) / 3.0;
            b.volume += pyramid;
            b.centre += pyramid * (0.75 * s.centre + 0.25 * base);
        }
        if( b.volume > VSMALL )
            b.centre /= b.volume;
        return b;
    };

    //- how bad a face between two cells is, or one on the boundary: above one
    //- when turned over, too far from square to the line between its cells, or
    //- too far off that line
    const auto judge = [&]
    (
        const DynList<vector>& corners,
        const body& own,
        const body* nei
    )
    {
        const shape s = shapeOf(corners);
        const scalar size = mag(s.area);
        if( own.volume < VSMALL || size < VSMALL )
            return GREAT;

        const vector n = s.area / size;
        const vector out = s.centre - own.centre;
        scalar least = size * (n & out) / 3.0 / own.volume;
        vector d = (n & out) * n;
        scalar worst(0.0);

        if( nei )
        {
            if( nei->volume < VSMALL )
                return GREAT;
            least =
                Foam::min
                (
                    least,
                    size * (n & (nei->centre - s.centre)) / 3.0 / nei->volume
                );
            d = nei->centre - own.centre;
            //- 65 degrees
            worst = 0.4226 * mag(d) / Foam::max(n & d, 1e-6 * mag(d));
        }
        if( least < VSMALL || (n & d) < VSMALL )
            return GREAT;
        worst = Foam::max(worst, 0.005 / least);

        const vector off = out - ((n & out) / (n & d)) * d;
        const vector offHat = off / (mag(off) + VSMALL);
        scalar width = 0.2 * mag(d);
        forAll(corners, pI)
            width =
                Foam::max(width, mag(offHat & (corners[pI] - s.centre)));

        return Foam::max(worst, mag(off) / (3.5 * width + VSMALL));
    };

    //- the wall face a layer cell stands on, -1 for any other cell
    const auto wallOf = [&](const label cellI)
    {
        const cell& c = mesh.cells()[cellI];
        forAll(c, fI)
        {
            const face& f = faces[c[fI]];
            if( neighbour[c[fI]] >= 0 || c.size() != f.size() + 2 )
                continue;
            label nSides(0);
            forAll(c, sI)
            {
                const face& side = faces[c[sI]];
                label nOn(0);
                forAll(side, pI)
                    nOn += f.which(side[pI]) >= 0 ? 1 : 0;
                nSides += c[sI] != c[fI] && side.size() == 4 && nOn == 2;
            }
            if( nSides == f.size() )
                return c[fI];
        }
        return label(-1);
    };

    //- the other end of the edge of a layer cell that stands on a wall point
    const auto topOver = [&](const label cellI, const face& f, const label pI)
    {
        const cell& c = mesh.cells()[cellI];
        forAll(c, fI)
        {
            const face& side = faces[c[fI]];
            const label pos = side.which(pI);
            if( pos < 0 )
                continue;
            if( f.which(side.nextLabel(pos)) < 0 )
                return side.nextLabel(pos);
            if( f.which(side.prevLabel(pos)) < 0 )
                return side.prevLabel(pos);
        }
        return pI;
    };

    //- the part of a layer cell between two shares of its height
    const auto sliceOf = [&]
    (
        const label cellI,
        const label wallI,
        const scalar low,
        const scalar high,
        const bool moved
    )
    {
        const face& f = faces[wallI];
        DynList<vector> corners;
        vector up(vector::zero);
        forAll(f, pI)
        {
            const vector p = at(f[pI], moved);
            corners.append(p);
            up += at(topOver(cellI, f, f[pI]), moved) - p;
        }
        up /= f.size();
        const shape s = shapeOf(corners);
        body b;
        b.volume = -(high - low) * (s.area & up);
        b.centre = s.centre + 0.5 * (low + high) * up;
        return b;
    };

    //- Layer cells are cut into thin slices later, which can turn over or skew
    //- where the whole cell is still fine: look at the lowest and highest one
    const auto badnessOfSlices = [&](const label faceI, const bool moved)
    {
        const face& f = faces[faceI];
        const label wallI = wallOf(owner[faceI]);

        if( neighbour[faceI] < 0 )
        {
            if( wallI != faceI )
                return scalar(0);

            //- the sides against the wall
            const shape s = shapeOf(cornersOf(f, moved));
            scalar least(1.0);
            forAll(f, pI)
            {
                const vector up =
                    at(topOver(owner[faceI], f, f[pI]), moved)
                  - at(f[pI], moved);
                least =
                    Foam::min
                    (
                        least, -(s.area & up) / (mag(s.area) * mag(up) + VSMALL)
                    );
            }
            return least < VSMALL ? GREAT : 0.4226 / least;
        }

        const label otherI = wallOf(neighbour[faceI]);
        if( f.size() != 4 || wallI < 0 || otherI < 0 )
            return scalar(0);

        scalar worst(0.0);
        const scalar shares[2][2] = {{0.0, 0.1}, {0.8, 1.0}};
        for(label i=0;i<2;++i)
        {
            const scalar low = shares[i][0], high = shares[i][1];
            DynList<vector> corners;
            forAll(f, pI)
            {
                const bool onWall = faces[wallI].which(f[pI]) >= 0;
                //- the end of the same column
                const label next = f.nextLabel(pI), prev = f.prevLabel(pI);
                const label endI =
                    (faces[wallI].which(next) >= 0) != onWall ? next : prev;
                const vector foot = at(onWall ? f[pI] : endI, moved);
                const vector head = at(onWall ? endI : f[pI], moved);
                corners.append(foot + (onWall ? low : high) * (head - foot));
            }
            const body own = sliceOf(owner[faceI], wallI, low, high, moved);
            const body nei =
                sliceOf(neighbour[faceI], otherI, low, high, moved);
            worst = Foam::max(worst, judge(corners, own, &nei));
        }
        return worst;
    };

    const auto badness = [&](const label faceI, const bool moved)
    {
        const body own = bodyOf(owner[faceI], moved);
        const scalar slices = badnessOfSlices(faceI, moved);
        const DynList<vector> corners = cornersOf(faces[faceI], moved);
        if( neighbour[faceI] < 0 )
            return Foam::max(slices, judge(corners, own, NULL));

        const body nei = bodyOf(neighbour[faceI], moved);
        return Foam::max(slices, judge(corners, own, &nei));
    };

    DynList<label, 64> around;
    forAllRow(pointCells, movedI, i)
    {
        const cell& c = mesh.cells()[pointCells(movedI, i)];
        forAll(c, fI)
            around.appendIfNotIn(c[fI]);
    }
    if( topI >= 0 )
    {
        forAllRow(pointCells, topI, i)
        {
            const cell& c = mesh.cells()[pointCells(topI, i)];
            forAll(c, fI)
                around.appendIfNotIn(c[fI]);
        }
    }

    forAll(around, i)
    {
        const scalar after = badness(around[i], true);
        if( after > 1.0 && after >= badness(around[i], false) )
            return false;
    }

    return true;
}

void meshSurfaceEngineModifier::moveBoundaryVertexNoUpdate
(
    const label bpI,
    const point& newP
)
{
    surfaceEngine_.mesh_.points()[surfaceEngine_.boundaryPoints()[bpI]] = newP;
}

void meshSurfaceEngineModifier::moveBoundaryVertex
(
    const label bpI,
    const point& newP
)
{
    const labelList& bPoints = surfaceEngine_.boundaryPoints();
    pointFieldPMG& points = surfaceEngine_.mesh_.points();
    points[bPoints[bpI]] = newP;

    if( surfaceEngine_.faceCentresPtr_ )
    {
        vectorField& faceCentres = *surfaceEngine_.faceCentresPtr_;
        const VRWGraph& pFaces = surfaceEngine_.pointFaces();
        const faceList::subList& bFaces = surfaceEngine_.boundaryFaces();

        forAllRow(pFaces, bpI, pfI)
        {
            const label bfI = pFaces(bpI, pfI);

            {
                const face& bf = bFaces[bfI];
                if( bf.empty() )
                {
                    faceCentres[bfI] = vector::zero;
                    continue;
                }
                vector c = vector::zero;
                forAll(bf, pI) c += points[bf[pI]];
                faceCentres[bfI] = c / bf.size();
            }
        }
    }

    if( surfaceEngine_.faceNormalsPtr_ )
    {
        vectorField& faceNormals = *surfaceEngine_.faceNormalsPtr_;
        const VRWGraph& pFaces = surfaceEngine_.pointFaces();
        const faceList::subList& bFaces = surfaceEngine_.boundaryFaces();

        forAllRow(pFaces, bpI, pfI)
        {
            const label bfI = pFaces(bpI, pfI);

            {
                const face& bf = bFaces[bfI];
                if( bf.size() < 3 )
                {
                    faceNormals[bfI] = vector::zero;
                    continue;
                }
                vector n = vector::zero;
                const point& p0 = points[bf[0]];
                for(label pI=1; pI<bf.size()-1; ++pI)
                    n += (points[bf[pI]]-p0)^(points[bf[pI+1]]-p0);
                faceNormals[bfI] = n;
            }
        }
    }

    if( surfaceEngine_.pointNormalsPtr_ && surfaceEngine_.faceNormalsPtr_ )
    {
        const vectorField& faceNormals = *surfaceEngine_.faceNormalsPtr_;
        const VRWGraph& pFaces = surfaceEngine_.pointFaces();
        const VRWGraph& pPoints = surfaceEngine_.pointPoints();

        vectorField& pn = *surfaceEngine_.pointNormalsPtr_;
        vector n(vector::zero);
        forAllRow(pFaces, bpI, pfI)
            n += faceNormals[pFaces(bpI, pfI)];

        const scalar l = mag(n);
        if( l > VSMALL )
        {
            n /= l;
        }
        else
        {
            n = vector::zero;
        }

        pn[bpI] = n;

        //- change normal of vertices connected to bpI
        forAllRow(pPoints, bpI, ppI)
        {
            const label bpJ = pPoints(bpI, ppI);
            n = vector::zero;
            forAllRow(pFaces, bpJ, pfI)
                n += faceNormals[pFaces(bpJ, pfI)];

            const scalar d = mag(n);
            if( d > VSMALL )
            {
                n /= d;
            }
            else
            {
                n = vector::zero;
            }

            pn[bpJ] = n;
        }
    }
}

void meshSurfaceEngineModifier::syncVerticesAtParallelBoundaries()
{
    if( !Pstream::parRun() )
        return;

    const Map<label>& globalToLocal =
        surfaceEngine_.globalToLocalBndPointAddressing();
    labelLongList syncNodes;
    forAllConstIter(Map<label>, globalToLocal, it)
        syncNodes.append(it());

    syncVerticesAtParallelBoundaries(syncNodes);
}

void meshSurfaceEngineModifier::syncVerticesAtParallelBoundaries
(
    const labelLongList& syncNodes
)
{
    if( !Pstream::parRun() )
        return;

    const VRWGraph& bpAtProcs = surfaceEngine_.bpAtProcs();
    const labelList& globalLabel =
        surfaceEngine_.globalBoundaryPointLabel();
    const Map<label>& globalToLocal =
        surfaceEngine_.globalToLocalBndPointAddressing();
    const DynList<label>& neiProcs = surfaceEngine_.bpNeiProcs();
    const labelList& bPoints = surfaceEngine_.boundaryPoints();
    const pointFieldPMG& points = surfaceEngine_.mesh().points();

    std::map<label, LongList<labelledPoint> > exchangeData;
    forAll(neiProcs, i)
        exchangeData.insert
        (
            std::make_pair(neiProcs[i], LongList<labelledPoint>())
        );

    //- construct the map
    forAll(syncNodes, snI)
    {
        const label bpI = syncNodes[snI];

        if( bpAtProcs.sizeOfRow(bpI) == 0 )
            continue;

        point p = points[bPoints[bpI]] / bpAtProcs.sizeOfRow(bpI);
        moveBoundaryVertexNoUpdate(bpI, p);

        forAllRow(bpAtProcs, bpI, i)
        {
            const label neiProc = bpAtProcs(bpI, i);
            if( neiProc == Pstream::myProcNo() )
                continue;

            exchangeData[neiProc].append(labelledPoint(globalLabel[bpI], p));
        }
    }

    //- exchange the data with other processors
    LongList<labelledPoint> receivedData;
    help::exchangeMap(exchangeData, receivedData);

    //- adjust the coordinates
    forAll(receivedData, i)
    {
        const labelledPoint& lp = receivedData[i];
        if( !globalToLocal.found(lp.pointLabel()) )
            continue;
        if( !globalToLocal.found(lp.pointLabel()) ) continue;
        const label bpI = globalToLocal[lp.pointLabel()];
        const point newP = points[bPoints[bpI]] + lp.coordinates();
        moveBoundaryVertexNoUpdate(bpI, newP);
    }
}

void meshSurfaceEngineModifier::updateGeometry
(
    const labelLongList& updateBndNodes
)
{
    const pointFieldPMG& points = surfaceEngine_.points();
    const faceList::subList& bFaces = surfaceEngine_.boundaryFaces();
    const VRWGraph& pFaces = surfaceEngine_.pointFaces();
    const labelList& bp = surfaceEngine_.bp();

    boolList updateFaces(bFaces.size(), false);
    // Serial: multiple bpI share faces -- updateFaces[...]=true races
    forAll(updateBndNodes, i)
    {
        const label bpI = updateBndNodes[i];
        forAllRow(pFaces, bpI, j)
            updateFaces[pFaces(bpI, j)] = true;
    }

    if( surfaceEngine_.faceCentresPtr_ )
    {
        vectorField& faceCentres = *surfaceEngine_.faceCentresPtr_;

        # ifdef USE_OMP
        # pragma omp parallel for if( updateFaces.size() > 1000 ) \
        schedule(dynamic, 100)
        # endif
        forAll(updateFaces, bfI)
        {
            if( updateFaces[bfI] )
            {
                const face& bf = bFaces[bfI];
                if( bf.empty() )
                {
                    faceCentres[bfI] = vector::zero;
                    continue;
                }
                vector c = vector::zero;
                forAll(bf, pI) c += points[bf[pI]];
                faceCentres[bfI] = c / bf.size();
            }
        }
    }

    if( surfaceEngine_.faceNormalsPtr_ )
    {
        vectorField& faceNormals = *surfaceEngine_.faceNormalsPtr_;

        # ifdef USE_OMP
        # pragma omp parallel for if( updateFaces.size() > 1000 ) \
        schedule(dynamic, 100)
        # endif
        forAll(updateFaces, bfI)
        {
            if( updateFaces[bfI] )
            {
                const face& bf = bFaces[bfI];
                if( bf.size() < 3 )
                {
                    faceNormals[bfI] = vector::zero;
                    continue;
                }
                vector n = vector::zero;
                const point& p0 = points[bf[0]];
                for(label pI=1; pI<bf.size()-1; ++pI)
                    n += (points[bf[pI]]-p0)^(points[bf[pI+1]]-p0);
                faceNormals[bfI] = n;
            }
        }
    }

    if( surfaceEngine_.pointNormalsPtr_ )
    {
        const vectorField& faceNormals = surfaceEngine_.faceNormals();

        boolList updateBndPoint(pFaces.size(), false);
        // Serial: multiple bpI share face points -- updateBndPoint[...]=true races
        forAll(updateBndNodes, i)
        {
            const label bpI = updateBndNodes[i];

            forAllRow(pFaces, bpI, pfI)
            {
                const face& bf = bFaces[pFaces(bpI, pfI)];

                forAll(bf, pI)
                {
                    const label bpJ = bp[bf[pI]];
                    if( bpJ >= 0 )
                        updateBndPoint[bpJ] = true;
                }
            }
        }

        vectorField& pn = *surfaceEngine_.pointNormalsPtr_;
        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 100)
        # endif
        forAll(updateBndPoint, bpI)
        {
            if( !updateBndPoint[bpI] )
                continue;

            vector n(vector::zero);
            forAllRow(pFaces, bpI, pfI)
                n += faceNormals[pFaces(bpI, pfI)];

            const scalar l = mag(n);
            if( l > VSMALL )
            {
                n /= l;
            }
            else
            {
                n = vector::zero;
            }

            pn[bpI] = n;
        }

        if( Pstream::parRun() )
        {
            //- update point normals at inter-processor boundaries
            const Map<label>& globalToLocal =
                surfaceEngine_.globalToLocalBndPointAddressing();
            const VRWGraph& bpAtProcs = surfaceEngine_.bpAtProcs();
            const DynList<label>& neiProcs = surfaceEngine_.bpNeiProcs();

            //- make sure that the points ar updated on all processors
            std::map<label, labelLongList> exchangeNodeLabels;
            forAll(neiProcs, i)
                exchangeNodeLabels[neiProcs[i]].clear();

            forAllConstIter(Map<label>, globalToLocal, it)
            {
                const label bpI = it();

                if( updateBndPoint[bpI] )
                {
                    forAllRow(bpAtProcs, bpI, i)
                    {
                        const label neiProc = bpAtProcs(bpI, i);

                        if( neiProc == Pstream::myProcNo() )
                            continue;

                        exchangeNodeLabels[neiProc].append(it.key());
                    }
                }
            }

            labelLongList receivedNodes;
            help::exchangeMap(exchangeNodeLabels, receivedNodes);

            forAll(receivedNodes, i)
            {
                if( !globalToLocal.found(receivedNodes[i]) )
                    continue;
                if( !globalToLocal.found(receivedNodes[i]) ) continue;
                updateBndPoint[globalToLocal[receivedNodes[i]]] = true;
            }


            //- start updating point normals
            std::map<label, LongList<labelledPoint> > exchangeData;
            forAll(neiProcs, i)
                exchangeData[neiProcs[i]].clear();

            //- prepare data for sending
            forAllConstIter(Map<label>, globalToLocal, iter)
            {
                const label bpI = iter();

                if( !updateBndPoint[bpI] )
                    continue;

                vector& n = pn[bpI];
                n = vector::zero;

                forAllRow(pFaces, bpI, pfI)
                    n += faceNormals[pFaces(bpI, pfI)];

                forAllRow(bpAtProcs, bpI, procI)
                {
                    const label neiProc = bpAtProcs(bpI, procI);
                    if( neiProc == Pstream::myProcNo() )
                        continue;

                    exchangeData[neiProc].append(labelledPoint(iter.key(), n));
                }
            }

            //- exchange data with other procs
            LongList<labelledPoint> receivedData;
            help::exchangeMap(exchangeData, receivedData);

            forAll(receivedData, i)
            {
                if( !globalToLocal.found(receivedData[i].pointLabel()) )
                    continue;
                if( !globalToLocal.found(receivedData[i].pointLabel()) ) continue;
                const label bpI = globalToLocal[receivedData[i].pointLabel()];
                pn[bpI] += receivedData[i].coordinates();
            }

            //- normalize vectors
            forAllConstIter(Map<label>, globalToLocal, it)
            {
                const label bpI = it();

                if( !updateBndPoint[bpI] )
                    continue;

                vector normal = pn[bpI];
                const scalar d = mag(normal);
                if( d > VSMALL )
                {
                    normal /= d;
                }
                else
                {
                    normal = vector::zero;
                }

                pn[bpI] = normal;
            }
        }
    }
    // Keep polyMeshGenAddressing geometry coherent with point motion.
    //
    // meshSurfaceEngine owns a separate set of geometry caches, updated
    // above.  polyMeshGenAddressing may also already contain cached
    // face centres/areas and cell centres/volumes.  If that demand-driven
    // object exists, update every FULL-MESH face incident to each moved
    // global mesh point.  Do not instantiate addressing solely for this
    // update.
    polyMeshGen& mesh = surfaceEngine_.mesh_;

    if( mesh.hasAddressingData() )
    {
        const polyMeshGenAddressing& addressing =
            mesh.addressingData();

        const VRWGraph& meshPointFaces =
            addressing.pointFaces();

        const labelList& bPoints =
            surfaceEngine_.boundaryPoints();

        boolList changedFace(mesh.faces().size(), false);

        forAll(updateBndNodes, i)
        {
            const label bpI = updateBndNodes[i];

            if( bpI < 0 || bpI >= bPoints.size() )
                continue;

            const label globalPtI = bPoints[bpI];

            if
            (
                globalPtI < 0 ||
                globalPtI >= meshPointFaces.size()
            )
            {
                continue;
            }

            forAllRow(meshPointFaces, globalPtI, pfI)
            {
                const label faceI =
                    meshPointFaces(globalPtI, pfI);

                if
                (
                    faceI >= 0 &&
                    faceI < changedFace.size()
                )
                {
                    changedFace[faceI] = true;
                }
            }
        }

        const_cast<polyMeshGenAddressing&>
        (
            addressing
        ).updateGeometry(changedFace);
    }

}

void meshSurfaceEngineModifier::updateGeometry()
{
    labelLongList updateBndNodes(surfaceEngine_.boundaryPoints().size());

    # ifdef USE_OMP
    # pragma omp parallel for if( updateBndNodes.size() > 10000 )
    # endif
    forAll(updateBndNodes, bpI)
        updateBndNodes[bpI] = bpI;

    updateGeometry(updateBndNodes);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
