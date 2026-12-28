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

#include <algorithm>
#include <vector>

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
    vectorField& centres
)
{
    const vectorField& fAreas = mesh.addressingData().faceAreas();
    const cellListPMG& cells = mesh.cells();
    const labelList& own = mesh.owner();

    centres.setSize(cells.size());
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

//- say which faces checkMesh will call wrong
void reportFaults(const polyMeshGen& mesh, const dictionary& meshDict)
{
    const scalar allowed(4.0);
    vectorField fCtrs;
    scalarField skewness;
    boolList wrongWay;
    faceFaults(mesh, fCtrs, skewness, wrongWay);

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
    const vectorField& fAreas = mesh.addressingData().faceAreas();
    vectorField cCtrs;
    signedFaceCentres(mesh, fCtrs);
    signedCentres(mesh, fCtrs, cCtrs);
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
    reportFaults(mesh, meshDict);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
