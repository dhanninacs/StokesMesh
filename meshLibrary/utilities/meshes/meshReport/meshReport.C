/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "meshReport.H"
#include "polyMeshGenAddressing.H"
#include "polyMeshGenChecks.H"
#include "PstreamReduceOps.H"
#include "mathematicalConstants.H"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <unistd.h>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace
{

//- the nearest of many points, by halving them along each axis in turn
class nearestPoint
{
    const std::vector<point>& points_;
    std::vector<label> order_;

    void sortPart(const label from, const label to, const direction axis)
    {
        if( to - from < 2 )
            return;

        const label middle = (from + to)/2;
        std::nth_element
        (
            order_.begin()+from, order_.begin()+middle, order_.begin()+to,
            [&](const label a, const label b)
            {
                return points_[a][axis] < points_[b][axis];
            }
        );
        sortPart(from, middle, (axis+1)%3);
        sortPart(middle+1, to, (axis+1)%3);
    }

    void findPart
    (
        const point& p,
        const label from,
        const label to,
        const direction axis,
        label& best,
        scalar& bestSqr
    ) const
    {
        if( from >= to )
            return;

        const label middle = (from + to)/2;
        const point& q = points_[order_[middle]];
        const scalar dSqr = magSqr(p - q);
        if( dSqr < bestSqr )
        {
            bestSqr = dSqr;
            best = order_[middle];
        }

        const scalar side = p[axis] - q[axis];
        const direction next = (axis+1)%3;
        if( side < 0 )
            findPart(p, from, middle, next, best, bestSqr);
        else
            findPart(p, middle+1, to, next, best, bestSqr);
        if( sqr(side) < bestSqr )
        {
            if( side < 0 )
                findPart(p, middle+1, to, next, best, bestSqr);
            else
                findPart(p, from, middle, next, best, bestSqr);
        }
    }

public:

    nearestPoint(const std::vector<point>& points)
    :
        points_(points),
        order_(points.size())
    {
        for(size_t i=0;i<order_.size();++i)
            order_[i] = i;
        sortPart(0, order_.size(), 0);
    }

    //- label of the nearest point, -1 without any
    label find(const point& p, scalar& distSqr) const
    {
        label best(-1);
        distSqr = GREAT;
        findPart(p, 0, order_.size(), 0, best, distSqr);
        return best;
    }
};

//- the volume inside the surface. Only a closed surface whose triangles all
//- face the same way has one; negative without
scalar volumeInside(const triSurf& surface)
{
    const pointField& points = surface.points();
    const VRWGraph& edgeFacets = surface.edgeFacets();
    const edgeLongList& edges = surface.edges();
    forAll(edgeFacets, eI)
    {
        if( edgeFacets.sizeOfRow(eI) != 2 )
            return -1;
        label forwards(0);
        for(label i=0;i<2;++i)
        {
            const labelledTri& t = surface[edgeFacets(eI, i)];
            for(label j=0;j<3;++j)
                if( t[j] == edges[eI][0] && t[(j+1)%3] == edges[eI][1] )
                    ++forwards;
        }
        if( forwards != 1 )
            return -1;
    }

    scalar inside(0);
    forAll(surface, triI)
    {
        const labelledTri& t = surface[triI];
        inside += (points[t[0]] & (points[t[1]] ^ points[t[2]]))/6.0;
    }

    return mag(inside);
}

//- say where the mesh stops short of the surface by more than a cell
void reportMissingPlaces
(
    const polyMeshGen& mesh,
    const triSurf& surface,
    const dictionary& meshDict,
    const bool canKeepCutCells
)
{
    //- points and centres of the wall faces, with the size of the face
    const faceListPMG& faces = mesh.faces();
    const pointFieldPMG& points = mesh.points();
    const vectorField& centres = mesh.addressingData().faceCentres();
    const vectorField& areas = mesh.addressingData().faceAreas();
    std::vector<point> known;
    std::vector<scalar> size;
    forAll(mesh.boundaries(), patchI)
    {
        const label start = mesh.boundaries()[patchI].patchStart();
        const label end = start + mesh.boundaries()[patchI].patchSize();
        for(label faceI=start;faceI<end;++faceI)
        {
            const scalar s = Foam::sqrt(mag(areas[faceI]));
            known.push_back(centres[faceI]);
            size.push_back(s);
            forAll(faces[faceI], pI)
            {
                known.push_back(points[faces[faceI][pI]]);
                size.push_back(s);
            }
        }
    }
    const nearestPoint nearest(known);

    //- distance from each point of the surface, over all processes
    const pointField& places = surface.points();
    scalarField distance(places.size()), cell(places.size(), 0.0);
    # ifdef USE_OMP
    # pragma omp parallel for schedule(dynamic, 100)
    # endif
    forAll(places, i)
    {
        const label found = nearest.find(places[i], distance[i]);
        distance[i] = Foam::sqrt(distance[i]);
        if( found >= 0 )
            cell[i] = size[found];
    }
    if( Pstream::parRun() )
    {
        const scalarField own(distance);
        Pstream::listCombineGather(distance, minEqOp<scalar>());
        Pstream::listCombineScatter(distance);
        forAll(cell, i)
            if( own[i] > distance[i] )
                cell[i] = 0.0;
        Pstream::listCombineGather(cell, maxEqOp<scalar>());
        Pstream::listCombineScatter(cell);
    }

    label nMissing(0), worst(-1);
    forAll(places, i)
    {
        if( distance[i] <= cell[i] )
            continue;
        ++nMissing;
        if( worst < 0 || distance[i] > distance[worst] )
            worst = i;
    }
    if( worst < 0 )
        return;

    Info << "It stops short of " << nMissing << " points of the surface by "
         << "more than a cell. The furthest is at " << places[worst] << ", "
         << distance[worst] << " away, where cells are " << cell[worst]
         << " wide" << endl;
    if
    (
        canKeepCutCells &&
        (
            !meshDict.found("keepCellsIntersectingBoundary") ||
            !readBool(meshDict.lookup("keepCellsIntersectingBoundary"))
        )
    )
    {
        Info << "What helps: keepCellsIntersectingBoundary yes; fills narrow "
             << "tips and passages. Smaller cells there, by hand in "
             << "objectRefinements or with cellsAcrossGaps in "
             << "automaticSizing, get closer too" << endl;
    }
    else
    {
        Info << "What helps: smaller cells there, by hand in "
             << "objectRefinements or with cellsAcrossGaps in "
             << "automaticSizing" << endl;
    }
}

//- the middle of every face as checkMesh has it: parts of a bent face that
//- look the other way count against it
void signedFaceCentres(const polyMeshGen& mesh, vectorField& centres)
{
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const vectorField& fAreas = mesh.addressingData().faceAreas();

    centres = mesh.addressingData().faceCentres();
    # ifdef USE_OMP
    # pragma omp parallel for schedule(static)
    # endif
    for(label faceI=0;faceI<faces.size();++faceI)
    {
        const face& f = faces[faceI];
        const scalar size = mag(fAreas[faceI]);
        if( f.size() == 3 || size < VSMALL )
            continue;

        const vector up = fAreas[faceI]/size;
        point middle(vector::zero);
        forAll(f, pI)
            middle += points[f[pI]];
        middle /= f.size();

        scalar all(0.0);
        vector moment(vector::zero);
        forAll(f, pI)
        {
            const point& a = points[f[pI]];
            const point& b = points[f.nextLabel(pI)];
            const scalar part = ((b - a) ^ (middle - a)) & up;
            all += part;
            moment += part*(a + b + middle);
        }
        centres[faceI] = (all > VSMALL ? moment/(3.0*all) : middle);
    }
}

//- the middle of every cell as checkMesh has it. The mesher's own leaves out
//- parts of cells that are turned over, which keeps it inside the cell, but
//- then a face can seem to be the right way round when checkMesh says no
void signedCentres
(
    const polyMeshGen& mesh,
    const vectorField& fCtrs,
    vectorField& centres,
    scalarField& volumes
)
{
    const vectorField& fAreas = mesh.addressingData().faceAreas();
    const cellListPMG& cells = mesh.cells();
    const labelList& own = mesh.owner();

    centres.setSize(cells.size());
    volumes.setSize(cells.size());
    # ifdef USE_OMP
    # pragma omp parallel for schedule(static)
    # endif
    for(label cellI=0;cellI<cells.size();++cellI)
    {
        const cell& c = cells[cellI];

        vector guess(vector::zero);
        forAll(c, fI)
            guess += fCtrs[c[fI]];
        guess /= c.size();

        vector moment(vector::zero);
        scalar volume(0.0);
        forAll(c, fI)
        {
            const label faceI = c[fI];
            scalar v = fAreas[faceI] & (fCtrs[faceI] - guess);
            if( own[faceI] != cellI )
                v = -v;
            moment += v*(0.75*fCtrs[faceI] + 0.25*guess);
            volume += v;
        }

        centres[cellI] = (mag(volume) > VSMALL ? moment/volume : guess);
        volumes[cellI] = volume;
    }
}

//- say which patches have no face in the mesh
void reportEmptyPatches(const polyMeshGen& mesh)
{
    label nEmpty(0);
    forAll(mesh.boundaries(), patchI)
    {
        const boundaryPatch& bp = mesh.boundaries()[patchI];
        if
        (
            bp.patchName() == "defaultFaces" ||
            returnReduce(bp.patchSize(), sumOp<label>()) > 0
        )
            continue;

        Info << (nEmpty++ ? ", " : "Without a face in the mesh: ")
             << bp.patchName();
    }
    if( nEmpty )
        Info << nl << "What helps: smaller cells there, by hand in "
             << "localRefinement or objectRefinements" << endl;
}

//- the shape of the mesh as checkMesh sees it
struct meshShape
{
    vectorField fCtrs;
    vectorField cCtrs;
    scalarField volumes;
    scalarField skewness;
    boolList wrongWay;

    meshShape(const polyMeshGen& mesh);
};

//- faces and cells of the last mesh that miss what flow solvers ask for
label nMissed_(0);

//- one line of the summary
void writeTarget
(
    const char* name,
    const char* end,
    const scalar worst,
    const label nOver,
    const char* what,
    const char* side,
    const scalar limit
)
{
    char line[160];
    const std::string many = nOver ? std::to_string(nOver) : "none";
    std::snprintf
    (
        line, sizeof(line), "  %-28s %s %.3f, %s of the %s %s %g",
        name, end, double(worst), many.c_str(), what, side, double(limit)
    );
    Info << line << endl;
    nMissed_ += nOver;
}

//- how many cells there are, and how the mesh stands against what flow
//- solvers ask for: the same five lines as from stokesmesh
void reportTargets(const polyMeshGen& mesh, const meshShape& shape)
{
    const scalar maxAngle(70), maxSkewness(4), minQuality(0.1), maxRatio(100);
    const scalar minFlat(0.5);
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const vectorField& fAreas = mesh.addressingData().faceAreas();
    const cellListPMG& cells = mesh.cells();
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();
    const label nFaces = shape.skewness.size();

    scalar angle(0), skewness(0), ratio(1), quality(1);
    scalar flat(1);
    label nAngle(0), nSkewness(0), nRatio(0), nQuality(0), nBent(0);

    # ifdef USE_OMP
    # pragma omp parallel for schedule(static) \
        reduction(max:angle,ratio) reduction(+:nAngle,nRatio)
    # endif
    for(label faceI=0;faceI<nInternal;++faceI)
    {
        const vector d = shape.cCtrs[nei[faceI]] - shape.cCtrs[own[faceI]];
        const scalar along =
            (d & fAreas[faceI])/(mag(d)*mag(fAreas[faceI]) + ROOTVSMALL);
        const scalar deg =
            Foam::acos(Foam::max(-1.0, Foam::min(1.0, along)))
           *180.0/constant::mathematical::pi;
        const scalar v = mag(shape.volumes[own[faceI]]);
        const scalar w = mag(shape.volumes[nei[faceI]]);
        const scalar r = Foam::max(v, w)/Foam::max(Foam::min(v, w), VSMALL);

        angle = Foam::max(angle, deg);
        ratio = Foam::max(ratio, r);
        nAngle += (deg > maxAngle);
        nRatio += (r > maxRatio);
    }

    # ifdef USE_OMP
    # pragma omp parallel for schedule(static) \
        reduction(max:skewness) reduction(+:nSkewness)
    # endif
    for(label faceI=0;faceI<nFaces;++faceI)
    {
        skewness = Foam::max(skewness, shape.skewness[faceI]);
        nSkewness += (shape.skewness[faceI] > maxSkewness);
    }

    //- net area over that of the surface: less than one where a face winds up
    //- and down, and then its middle depends on who works it out
    # ifdef USE_OMP
    # pragma omp parallel for schedule(static) \
        reduction(min:flat) reduction(+:nBent)
    # endif
    for(label faceI=0;faceI<nFaces;++faceI)
    {
        const face& f = faces[faceI];
        if( f.size() < 4 )
            continue;

        point middle(vector::zero);
        forAll(f, pI)
            middle += points[f[pI]];
        middle /= f.size();

        scalar surface(0.0);
        forAll(f, pI)
        {
            const point& a = points[f[pI]];
            const point& b = points[f.nextLabel(pI)];
            surface += 0.5*mag((a - middle) ^ (b - middle));
        }
        if( surface < VSMALL )
            continue;

        const scalar share = mag(fAreas[faceI])/surface;
        flat = Foam::min(flat, share);
        nBent += (share < minFlat);
    }

    # ifdef USE_OMP
    # pragma omp parallel for schedule(static) \
        reduction(min:quality) reduction(+:nQuality)
    # endif
    for(label cellI=0;cellI<cells.size();++cellI)
    {
        const cell& c = cells[cellI];
        const point& middle = shape.cCtrs[cellI];
        scalar q(1);
        forAll(c, fI)
        {
            const label faceI = c[fI];
            const bool isOwner = (own[faceI] == cellI);
            const vector n =
                (isOwner ? 1.0 : -1.0)*fAreas[faceI]
               /(mag(fAreas[faceI]) + VSMALL);
            const vector to = shape.fCtrs[faceI] - middle;
            q = Foam::min(q, (n & to)/(mag(to) + VSMALL));
            if( faceI < nInternal )
            {
                const vector d =
                    shape.cCtrs[isOwner ? nei[faceI] : own[faceI]] - middle;
                q = Foam::min(q, (n & d)/(mag(d) + VSMALL));
            }
        }
        quality = Foam::min(quality, q);
        nQuality += (q < minQuality);
    }

    reduce(angle, maxOp<scalar>());
    reduce(skewness, maxOp<scalar>());
    reduce(ratio, maxOp<scalar>());
    reduce(quality, minOp<scalar>());
    reduce(nAngle, sumOp<label>());
    reduce(nSkewness, sumOp<label>());
    reduce(nRatio, sumOp<label>());
    reduce(nQuality, sumOp<label>());
    reduce(flat, minOp<scalar>());
    reduce(nBent, sumOp<label>());

    Info << "The mesh has " << returnReduce(cells.size(), sumOp<label>())
         << " cells. Against what flow solvers ask for:" << endl;
    nMissed_ = 0;
    writeTarget
    (
        "non-orthogonality", "highest", angle, nAngle, "faces", "over", maxAngle
    );
    writeTarget
    (
        "skewness", "highest", skewness, nSkewness, "faces", "over", maxSkewness
    );
    writeTarget
    (
        "orthogonal quality", "lowest", quality, nQuality, "cells", "under",
        minQuality
    );
    writeTarget
    (
        "volume ratio", "highest", ratio, nRatio, "faces", "over", maxRatio
    );
    writeTarget
    (
        "face flatness", "lowest", flat, nBent, "faces", "under", minFlat
    );
}

//- say which faces checkMesh will call wrong
void reportFaults
(
    const polyMeshGen& mesh,
    const meshShape& shape,
    const dictionary& meshDict
)
{
    const scalar allowed(4.0);
    const vectorField& fCtrs = shape.fCtrs;
    const scalarField& skewness = shape.skewness;
    const boolList& wrongWay = shape.wrongWay;

    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();

    label nSkewed(0), nWrong(0), worst(-1);
    forAll(skewness, faceI)
    {
        if( skewness[faceI] > allowed )
            ++nSkewed;
        if( wrongWay[faceI] )
            ++nWrong;
        if( skewness[faceI] <= allowed && !wrongWay[faceI] )
            continue;

        //- a face the wrong way round is worse than any skewed one
        if
        (
            worst < 0 ||
            (wrongWay[faceI] && !wrongWay[worst]) ||
            (
                wrongWay[faceI] == wrongWay[worst] &&
                skewness[faceI] > skewness[worst]
            )
        )
            worst = faceI;
    }

    //- the worst of all processes says where it is
    scalar badness(-1);
    if( worst >= 0 )
        badness = skewness[worst] + (wrongWay[worst] ? GREAT/2 : 0.0);
    const scalar worstBadness = returnReduce(badness, maxOp<scalar>());
    reduce(nSkewed, sumOp<label>());
    reduce(nWrong, sumOp<label>());
    if( worstBadness < 0 )
        return;

    point place(-GREAT, -GREAT, -GREAT);
    word patch;
    if( badness >= worstBadness )
    {
        place = fCtrs[worst];

        //- the wall its cells stand on
        const cellListPMG& cells = mesh.cells();
        for(label side=0;side<2 && patch.empty();++side)
        {
            const label cellI =
                side ? (worst < nInternal ? nei[worst] : -1) : own[worst];
            if( cellI < 0 )
                continue;
            forAll(cells[cellI], fI)
                forAll(mesh.boundaries(), patchI)
                {
                    const boundaryPatch& bp = mesh.boundaries()[patchI];
                    const label in = cells[cellI][fI] - bp.patchStart();
                    if( in >= 0 && in < bp.patchSize() )
                        patch = bp.patchName();
                }
        }
    }
    reduce(place, maxOp<point>());
    reduce(patch, maxOp<word>());

    Info << "Faces checkMesh will complain about: " << nWrong << " the wrong "
         << "way round, " << nSkewed << " with a skewness above " << allowed
         << ". The worst is at " << place;
    if( !patch.empty() )
        Info << ", next to " << patch;
    Info << nl << "What helps: stokesmesh improve on the finished mesh. If "
         << "faces are left, ";
    if( meshDict.isDict("boundaryLayers") )
        Info << "the same layers on all walls that meet there, or fewer of "
             << "them; and ";
    Info << "smaller cells there, by hand in objectRefinements" << endl;
}

meshShape::meshShape(const polyMeshGen& mesh)
{
    const vectorField& fAreas = mesh.addressingData().faceAreas();
    signedFaceCentres(mesh, fCtrs);
    signedCentres(mesh, fCtrs, cCtrs, volumes);
    const faceListPMG& faces = mesh.faces();
    const pointFieldPMG& points = mesh.points();
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();

    label nCheck(nInternal);
    forAll(mesh.boundaries(), patchI)
        nCheck += mesh.boundaries()[patchI].patchSize();

    skewness.setSize(nCheck);
    wrongWay.setSize(nCheck);
    # ifdef USE_OMP
    # pragma omp parallel for schedule(static)
    # endif
    for(label faceI=0;faceI<nCheck;++faceI)
    {
        const bool internal = faceI < nInternal;
        const vector Cpf = fCtrs[faceI] - cCtrs[own[faceI]];
        const vector& Sf = fAreas[faceI];

        vector d;
        if( internal )
        {
            d = cCtrs[nei[faceI]] - cCtrs[own[faceI]];
        }
        else
        {
            const vector n = Sf/(mag(Sf) + ROOTVSMALL);
            d = n*(n & Cpf);
        }

        const vector sv = Cpf - ((Sf & Cpf)/((Sf & d) + ROOTVSMALL))*d;
        const scalar magSv = mag(sv);
        const vector svHat = sv/(magSv + ROOTVSMALL);

        scalar fd = (internal ? 0.2 : 0.4)*mag(d) + ROOTVSMALL;
        const face& f = faces[faceI];
        forAll(f, pI)
            fd = Foam::max(fd, mag(svHat & (points[f[pI]] - fCtrs[faceI])));

        skewness[faceI] = magSv/fd;
        wrongWay[faceI] =
            (Sf & Cpf) < 0 ||
            (internal && (Sf & (cCtrs[nei[faceI]] - fCtrs[faceI])) < 0);
    }
}

} // End anonymous namespace

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void faceFaults
(
    const polyMeshGen& mesh,
    vectorField& fCtrs,
    scalarField& skewness,
    boolList& wrongWay
)
{
    meshShape shape(mesh);
    fCtrs.transfer(shape.fCtrs);
    skewness.transfer(shape.skewness);
    wrongWay.transfer(shape.wrongWay);
}

void reportQuality(const polyMeshGen& mesh)
{
    reportTargets(mesh, meshShape(mesh));
}

void askToImprove(const fileName& casePath)
{
    if( !nMissed_ || Pstream::parRun() )
        return;

    Info << "To get the rest better: stokesmesh improve " << casePath
         << " --tries 3" << endl;

    //- only a person can answer. stokesmesh looks again, more closely
    if( !isatty(0) || !isatty(1) )
        return;

    # ifdef _WIN32
    const char* nothing = " >NUL 2>&1";
    const std::string quoted = "\"" + casePath + "\"";
    # else
    const char* nothing = " >/dev/null 2>&1";
    std::string quoted("'");
    for(const char c : casePath)
        quoted += (c == '\'' ? std::string("'\\''") : std::string(1, c));
    quoted += "'";
    # endif

    if( std::system((std::string("stokesmesh --version") + nothing).c_str()) )
        return;
    if( std::system(("stokesmesh improve " + quoted + " --ask").c_str()) )
        Info << "The mesh is as the mesher left it" << endl;
}

void reportMesh
(
    const polyMeshGen& mesh,
    const triSurf& surface,
    const dictionary& meshDict,
    const bool canKeepCutCells
)
{
    const scalar inside = volumeInside(surface);
    if( inside > VSMALL )
    {
        const scalar filled =
            returnReduce
            (
                sum(mesh.addressingData().cellVolumes()),
                sumOp<scalar>()
            );
        const scalar percent = 100.0*filled/inside;

        Info << "The mesh fills " << percent << " % of the volume inside the "
             << "surface" << endl;
        if( percent < 90 || percent > 110 )
        {
            WarningInFunction
                << "The mesh is not the whole part. Use smaller cells"
                << (canKeepCutCells ? ", " : " or ")
                << "cellsAcrossGaps in automaticSizing"
                << (canKeepCutCells ? ", or keepCellsIntersectingBoundary" : "")
                << endl;
        }
        if( percent < 99 )
            reportMissingPlaces(mesh, surface, meshDict, canKeepCutCells);
    }

    reportEmptyPatches(mesh);
    const meshShape shape(mesh);
    reportFaults(mesh, shape, meshDict);
    reportTargets(mesh, shape);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
