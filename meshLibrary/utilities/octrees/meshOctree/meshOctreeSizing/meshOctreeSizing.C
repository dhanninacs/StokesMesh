/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "meshOctreeSizing.H"
#include "meshOctreeModifier.H"
#include "helperFunctions.H"
#include "mathematicalConstants.H"
#include "IFstream.H"

namespace Foam
{

namespace
{
    //- does the triangle list the edge's points in the edge's own order
    inline bool runsAlong(const labelledTri& t, const edge& e)
    {
        for(label i=0;i<3;++i)
            if( t[i] == e[0] )
                return t[(i+1)%3] == e[1];
        return false;
    }
}

meshOctreeSizing::rules::rules()
:
    minCellSize(0),
    angle(0),
    gapCells(0),
    partCells(0),
    largestGap(VGREAT),
    sticky(0),
    triangleCells(0),
    rows(1),
    fixed(false)
{}

void meshOctreeSizing::rules::read(const dictionary& dict)
{
    dict.readIfPresent("minCellSize", minCellSize);
    dict.readIfPresent("curvatureAngle", angle);
    dict.readIfPresent("cellsAcrossGaps", gapCells);
    dict.readIfPresent("cellsBetweenParts", partCells);
    dict.readIfPresent("largestGap", largestGap);
    dict.readIfPresent("stickyDistance", sticky);
    dict.readIfPresent("cellsPerTriangleEdge", triangleCells);
    dict.readIfPresent("cellsBetweenLevels", rows);
    dict.readIfPresent("fixedSize", fixed);

    if( minCellSize <= 0 )
    {
        FatalIOErrorInFunction(dict)
            << "automaticSizing needs a minCellSize above zero"
            << exit(FatalIOError);
    }
    if
    (
        angle < 0 || gapCells < 0 || partCells < 0 || sticky < 0
     || triangleCells < 0 || rows < 0
    )
    {
        FatalIOErrorInFunction(dict)
            << "The settings of automaticSizing cannot be negative"
            << exit(FatalIOError);
    }
}

meshOctreeSizing::meshOctreeSizing
(
    meshOctree& octree,
    const dictionary& dict,
    const scalar scaling,
    const bool hexRefinement
)
:
    octree_(octree),
    surface_(octree.surface()),
    rays_(surface_),
    rules_(),
    hexRefinement_(hexRefinement),
    bend_(),
    edge_(surface_.size()),
    inwards_(),
    part_(),
    sizeAt_(),
    sizeThere_()
{
    rules everywhere;
    everywhere.read(dict);
    rules_.setSize(surface_.patches().size(), everywhere);

    if( dict.isDict("patches") )
    {
        const dictionary& own = dict.subDict("patches");
        const wordList names = own.toc();
        forAll(names, i)
        {
            const labelList ids = surface_.findPatches(names[i]);
            if( ids.empty() )
            {
                WarningInFunction
                    << "automaticSizing: there is no patch " << names[i]
                    << endl;
            }
            forAll(ids, j)
                rules_[ids[j]].read(own.subDict(names[i]));
        }
    }

    // The mesher can work on a larger or smaller octree than asked for, so
    // that its cells come out right after the surface is moved to
    forAll(rules_, i)
        rules_[i].minCellSize *= scaling;

    if( dict.found("sizesFrom") )
    {
        const fileName name(dict.lookup("sizesFrom"));
        IFstream file(name);
        if( !file.good() )
        {
            FatalIOErrorInFunction(dict)
                << "Cannot read the cell sizes from " << name
                << exit(FatalIOError);
        }
        const List<FixedList<scalar, 4>> entries(file);
        sizeAt_.setSize(entries.size());
        sizeThere_.setSize(entries.size());
        forAll(entries, i)
        {
            sizeAt_[i] =
                point(entries[i][0], entries[i][1], entries[i][2]);
            sizeThere_[i] = Foam::max
            (
                scaling*entries[i][3],
                everywhere.minCellSize*scaling
            );
        }
        Info << "Read " << entries.size() << " cell sizes from " << name
             << endl;
    }

    const pointField& points = surface_.points();
    forAll(surface_, triI)
    {
        const labelledTri& t = surface_[triI];
        edge_[triI] = Foam::min
        (
            mag(points[t[1]] - points[t[0]]),
            Foam::min
            (
                mag(points[t[2]] - points[t[1]]),
                mag(points[t[0]] - points[t[2]])
            )
        );
    }

    findBends();
    findParts();
    findInwards();
}

void meshOctreeSizing::findBends()
{
    // A wall that turns by an angle between two triangles, over the distance
    // between their middles, bends with that angle over that distance.
    // Larger turns than this are edges of the part, not curvature
    const scalar sharp = 35.0*constant::mathematical::pi/180.0;

    const pointField& points = surface_.points();
    const VRWGraph& edgeFacets = surface_.edgeFacets();
    const edgeLongList& edges = surface_.edges();
    bend_.setSize(surface_.size(), 0.0);

    forAll(edgeFacets, eI)
    {
        if( edgeFacets.sizeOfRow(eI) != 2 )
            continue;

        const label a = edgeFacets(eI, 0), b = edgeFacets(eI, 1);
        const vector na = surface_[a].area(points);
        const vector nb = surface_[b].area(points);
        const scalar size = mag(na)*mag(nb), length = edges[eI].mag(points);
        if( size < VSMALL || length < VSMALL )
            continue;

        // The two may be written with opposite turning directions
        scalar c = (na & nb)/size;
        const labelledTri& ta = surface_[a];
        const labelledTri& tb = surface_[b];
        const bool sameWay =
            runsAlong(ta, edges[eI]) == runsAlong(tb, edges[eI]);
        if( sameWay )
            c = -c;

        const scalar turn = Foam::acos(Foam::max(-1.0, Foam::min(1.0, c)));
        if( turn > sharp )
            continue;

        const scalar apart = (mag(na) + mag(nb))/length;
        const scalar bend = turn/apart;
        bend_[a] = Foam::max(bend_[a], bend);
        bend_[b] = Foam::max(bend_[b], bend);
    }
}

void meshOctreeSizing::findParts()
{
    const VRWGraph& neighbours = surface_.facetFacets();
    part_.setSize(surface_.size(), -1);
    label nParts(0);
    DynamicList<label> front;
    forAll(part_, seedI)
    {
        if( part_[seedI] >= 0 )
            continue;
        part_[seedI] = nParts;
        front.append(seedI);
        while( front.size() )
        {
            const label triI = front.remove();
            forAllRow(neighbours, triI, i)
            {
                const label triJ = neighbours(triI, i);
                if( part_[triJ] < 0 )
                {
                    part_[triJ] = nParts;
                    front.append(triJ);
                }
            }
        }
        ++nParts;
    }
}

void meshOctreeSizing::findInwards()
{
    const pointField& points = surface_.points();
    inwards_.setSize(surface_.size(), vector::zero);
    const scalar near = 1e-9*rays_.span();

    # ifdef USE_OMP
    # pragma omp parallel for schedule(dynamic, 200)
    # endif
    forAll(surface_, triI)
    {
        vector n = surface_[triI].area(points);
        if( mag(n) < VSMALL )
            continue;
        n /= mag(n);
        const point c = surface_[triI].centre(points);
        const label ahead = rays_.crossings(c, n, near) % 2;
        const label behind = rays_.crossings(c, -n, near) % 2;
        if( ahead != behind )
            inwards_[triI] = ahead ? n : -n;
        else
            // An open surface. Trust the way the triangle is written
            inwards_[triI] = -n;
    }
}

scalar meshOctreeSizing::wanted
(
    const label triI,
    const point& near,
    scalar& depth
) const
{
    depth = 0;
    const rules& r = rules_[surface_[triI].region()];
    if( r.fixed )
        return VGREAT;

    scalar size(VGREAT);

    if( r.angle > 0 && bend_[triI] > VSMALL )
    {
        size = Foam::min
        (
            size,
            r.angle*constant::mathematical::pi/180.0/bend_[triI]
        );
    }

    if( r.triangleCells > 0 && edge_[triI] > VSMALL )
        size = Foam::min(size, edge_[triI]/r.triangleCells);

    if( (r.gapCells > 0 || r.partCells > 0) && mag(inwards_[triI]) > 0.5 )
    {
        const point from =
            help::nearestPointOnTheTriangle(triI, surface_, near);
        const surfaceRays::hit hit = rays_.first
        (
            from,
            inwards_[triI],
            Foam::max(r.sticky, 1e-9*rays_.span()),
            r.largestGap
        );
        if( hit.found() && (inwards_[hit.triangle] & inwards_[triI]) < -0.5 )
        {
            const bool other = part_[hit.triangle] != part_[triI];
            const scalar cells =
                other && r.partCells > 0 ? r.partCells : r.gapCells;
            if( cells > 0 )
            {
                size = Foam::min(size, hit.distance/cells);
                depth = 0.5*hit.distance;
            }
        }
    }

    size = Foam::max(size, r.minCellSize);
    depth = Foam::max(depth, r.rows*size);
    return size;
}

template<class Wanted>
label meshOctreeSizing::refine(const Wanted& wantedInLeaf, const word& what)
{
    meshOctreeModifier modifier(octree_);
    const LongList<meshOctreeCube*>& leaves = modifier.leavesAccess();
    label total(0);

    while( true )
    {
        labelList marked(leaves.size(), 0);
        scalarList thickness(leaves.size(), 0.0);
        label n(0);

        # ifdef USE_OMP
        # pragma omp parallel for schedule(dynamic, 50) reduction(+:n)
        # endif
        forAll(leaves, leafI)
        {
            const scalar size = leaves[leafI]->size(octree_.rootBox());
            scalar around(0);
            if( size > 1.001*wantedInLeaf(leafI, around) )
            {
                marked[leafI] = 1;
                thickness[leafI] = around;
                ++n;
            }
        }

        if( n == 0 )
            break;
        total += n;
        modifier.refineSelectedBoxesAndAdditionalLayers(marked, thickness);
    }

    Info << "Split " << total << " boxes for " << what << endl;
    return total;
}

void meshOctreeSizing::refine()
{
    if( Pstream::parRun() )
    {
        FatalErrorInFunction
            << "automaticSizing is not available when meshing over MPI"
            << exit(FatalError);
    }

    meshOctreeModifier modifier(octree_);
    const LongList<meshOctreeCube*>& leaves = modifier.leavesAccess();
    const boundBox& root = octree_.rootBox();

    bool any(false);
    forAll(rules_, i)
        any |=
            rules_[i].angle > 0 || rules_[i].gapCells > 0
         || rules_[i].partCells > 0 || rules_[i].triangleCells > 0;

    if( any )
    {
        refine
        (
            [&](const label leafI, scalar& around)
            {
                const meshOctreeCube& oc = *leaves[leafI];
                scalar size(VGREAT);
                if( !oc.hasContainedElements() )
                    return size;

                const point c = oc.centre(root);
                const VRWGraph& inLeaf = oc.slotPtr()->containedTriangles_;
                forAllRow(inLeaf, oc.containedElements(), i)
                {
                    const label triI = inLeaf(oc.containedElements(), i);
                    scalar depth;
                    const scalar s = wanted(triI, c, depth);
                    size = Foam::min(size, s);
                    if( oc.size(root) > 1.001*s )
                        around = Foam::max(around, depth);
                }
                return size;
            },
            "the shape of the surface"
        );
    }

    if( sizeAt_.size() )
    {
        // Which points lie in which box changes as boxes are split
        while( true )
        {
            labelList marked(leaves.size(), 0);
            scalarList thickness(leaves.size(), 0.0);
            label n(0);
            forAll(sizeAt_, i)
            {
                const label leafI =
                    octree_.findLeafContainingVertex(sizeAt_[i]);
                if( leafI < 0 || marked[leafI] )
                    continue;
                if( leaves[leafI]->size(root) > 1.001*sizeThere_[i] )
                {
                    marked[leafI] = 1;
                    ++n;
                }
            }
            if( n == 0 )
                break;
            modifier.refineSelectedBoxesAndAdditionalLayers
            (
                marked,
                thickness
            );
        }
        Info << "Split boxes for the sizes read from the file" << endl;
    }
}

} // End namespace Foam

// ************************************************************************* //
