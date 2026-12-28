/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Part of StokesMesh
     \\/     M anipulation  |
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
    Lines drawn on a surface: the triangles they cross are cut along them, so
    that every line is a chain of edges.

\*---------------------------------------------------------------------------*/

#ifndef drawnLines_H
#define drawnLines_H

#include "triSurf.H"
#include "DynList.H"
#include "HashSet.H"
#include "triSurfModifier.H"
#include "boundBox.H"
#include "IFstream.H"

#include <algorithm>
#include <sstream>
#include <vector>

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class drawnLines Declaration
\*---------------------------------------------------------------------------*/

class drawnLines
{
    typedef HashSet<edge, Hash<edge> > edgeSet;

    // Private data

        //- Points and triangles, and the triangles at each point
        LongList<point> points_;
        LongList<labelledTri> facets_;
        std::vector<DynList<label> > at_;

        geometricSurfacePatchList patches_;

        //- Edges that are part of a line
        edgeSet marked_;

        //- A cut that comes nearer to a point than this part of the longest
        //- edge there goes through the point
        static constexpr scalar near_ = 1e-3;


    // Private member functions

        scalar longest(const labelledTri& t) const
        {
            scalar l(0.0);
            forAll(t, k)
                l = max(l, mag(points_[t[(k + 1)%3]] - points_[t[k]]));
            return l;
        }

        label newPoint(const point& p)
        {
            points_.append(p);
            at_.push_back(DynList<label>());
            return points_.size() - 1;
        }

        void leave(const label pointI, const label facetI)
        {
            DynList<label>& own = at_[pointI];
            DynList<label> others;
            forAll(own, i)
                if( own[i] != facetI )
                    others.append(own[i]);
            own = others;
        }

        void addFacet(const label a, const label b, const label c, const label region)
        {
            const label facetI = facets_.size();
            facets_.append(labelledTri(a, b, c, region));
            at_[a].append(facetI);
            at_[b].append(facetI);
            at_[c].append(facetI);
        }

        //- A new point on the edge, all triangles there cut in two
        label splitEdge(const edge& e, const point& p)
        {
            const label pointI = newPoint(p);
            const DynList<label> own(at_[e.start()]);
            forAll(own, i)
            {
                const labelledTri t = facets_[own[i]];
                label from(-1);
                forAll(t, k)
                    if( edge(t[k], t[(k + 1)%3]) == e )
                        from = k;
                if( from < 0 )
                    continue;
                const label a = t[from], b = t[(from + 1)%3], c = t[(from + 2)%3];
                facets_[own[i]] = labelledTri(a, pointI, c, t.region());
                leave(b, own[i]);
                at_[pointI].append(own[i]);
                addFacet(pointI, b, c, t.region());
            }
            if( marked_.found(e) )
            {
                marked_.erase(e);
                marked_.insert(edge(e.start(), pointI));
                marked_.insert(edge(pointI, e.end()));
            }
            return pointI;
        }

        //- The point of a triangle that is nearest to p, also of one that is
        //- next to nothing but an edge
        point nearest(const labelledTri& t, const point& p) const
        {
            const point& a = points_[t[0]];
            const vector ab = points_[t[1]] - a, ac = points_[t[2]] - a;
            const vector n = ab ^ ac;
            const scalar size = magSqr(n);
            if( size > 0.0 )
            {
                const vector ap = p - a;
                const scalar v = ((ap ^ ac) & n)/size, w = ((ab ^ ap) & n)/size;
                if( v >= 0.0 && w >= 0.0 && v + w <= 1.0 )
                    return a + v*ab + w*ac;
            }
            point best(a);
            forAll(t, k)
            {
                const point& s = points_[t[k]];
                const vector e = points_[t[(k + 1)%3]] - s;
                const scalar l = magSqr(e);
                const scalar x =
                    l > 0.0 ? max(0.0, min(1.0, ((p - s) & e)/l)) : 0.0;
                const point q = s + x*e;
                if( magSqr(q - p) < magSqr(best - p) )
                    best = q;
            }
            return best;
        }

        //- Which way the surface looks at a point: all triangles there, each
        //- by its angle
        vector looks(const label pointI) const
        {
            vector up(vector::zero);
            const DynList<label>& own = at_[pointI];
            forAll(own, i)
            {
                const labelledTri& t = facets_[own[i]];
                const label k = t[0] == pointI ? 0 : t[1] == pointI ? 1 : 2;
                const vector a = points_[t[(k + 1)%3]] - points_[pointI];
                const vector b = points_[t[(k + 2)%3]] - points_[pointI];
                const vector n = a ^ b;
                if( mag(n) > 0.0 )
                    up += Foam::atan2(mag(n), a & b)*n/mag(n);
            }
            return up/(mag(up) + VSMALL);
        }

        //- The point of the surface nearest to p, made if there is none
        label place(const point& p, const scalar most)
        {
            label best(-1);
            scalar least(VGREAT);
            forAll(facets_, facetI)
            {
                const labelledTri& t = facets_[facetI];
                //- no point of it is nearer than its corner less its size
                const scalar size = longest(t);
                const scalar far = mag(points_[t[0]] - p) - size;
                if( far > 0.0 && far*far >= least )
                    continue;
                const scalar d = magSqr(nearest(t, p) - p);
                if( d < least )
                {
                    least = d;
                    best = facetI;
                }
            }
            if( best < 0 || least > most*most )
                FatalErrorInFunction
                    << "The line's point " << p << " is "
                    << Foam::sqrt(least) << " away from the surface"
                    << exit(FatalError);

            const labelledTri t = facets_[best];
            const point q = nearest(t, p);
            const scalar close = near_*longest(t);

            forAll(t, k)
                if( mag(points_[t[k]] - q) < close )
                    return t[k];
            forAll(t, k)
            {
                const edge e(t[k], t[(k + 1)%3]);
                const point& a = points_[e.start()];
                vector along = points_[e.end()] - a;
                along /= mag(along) + VSMALL;
                const point foot = a + ((q - a) & along)*along;
                if( mag(foot - q) < close )
                    return splitEdge(e, foot);
            }

            const label pointI = newPoint(q);
            facets_[best] = labelledTri(t[0], t[1], pointI, t.region());
            leave(t[2], best);
            at_[pointI].append(best);
            addFacet(t[1], t[2], pointI, t.region());
            addFacet(t[2], t[0], pointI, t.region());
            return pointI;
        }

        //- Along the surface from one point to another, in the plane through
        //- both that stands on the surface. Cuts that go through a point near
        //- by leave it, so the plane is laid anew from every point
        void follow
        (
            const label from,
            const label to,
            const vector& up
        )
        {
            const point start = points_[from], stop = points_[to];
            const label most = 10*facets_.size() + 1000;
            scalar gone(0.0);
            HashSet<label, Hash<label> > passed;
            label current(from);
            while( current != to )
            {
                const point c = points_[current];
                const vector across = (stop - c) ^ up;
                const DynList<label>& own = at_[current];

                //- the triangle through which the plane leaves this point: its
                //- corners are to the right of it and to the left
                label next(-1), right(-1), left(-1);
                scalar least(VGREAT), dRight(0.0), dLeft(0.0);
                forAll(own, i)
                {
                    const labelledTri& t = facets_[own[i]];
                    const label k =
                        t[0] == current ? 0 : t[1] == current ? 1 : 2;
                    const label a = t[(k + 1)%3], b = t[(k + 2)%3];
                    if( a == to || b == to )
                    {
                        next = to;
                        break;
                    }
                    const scalar da = (points_[a] - c) & across;
                    const scalar db = (points_[b] - c) & across;
                    if( da <= 0.0 || db > 0.0 )
                        continue;
                    //- of several, the one that brings us nearest
                    const point p = points_[a]
                      + da/(da - db)*(points_[b] - points_[a]);
                    if( magSqr(p - stop) < least )
                    {
                        least = magSqr(p - stop);
                        right = a;
                        left = b;
                        dRight = da;
                        dLeft = -db;
                    }
                }
                if
                (
                    (next != to && right < 0)
                 || gone > 4.0*mag(stop - start)
                 || passed.size() > most
                )
                    FatalErrorInFunction
                        << "The line from " << start << " to " << stop
                        << " cannot be followed beyond " << c
                        << ": draw points between" << exit(FatalError);

                if( next != to )
                {
                    const scalar x = dRight/(dRight + dLeft);
                    if( x < near_ && !passed.found(right) )
                        next = right;
                    else if( x > 1.0 - near_ && !passed.found(left) )
                        next = left;
                    else
                    {
                        const point p = points_[right]
                          + x*(points_[left] - points_[right]);
                        next = splitEdge(edge(right, left), p);
                    }
                }

                marked_.insert(edge(current, next));
                gone += mag(points_[next] - c);
                passed.insert(current);
                current = next;
            }
        }


public:

    // Constructors

        drawnLines(const triSurf& surface)
        :
            points_(surface.points().size()),
            facets_(surface.size()),
            at_(surface.points().size()),
            patches_(surface.patches()),
            marked_()
        {
            forAll(surface.points(), pointI)
                points_[pointI] = surface.points()[pointI];
            forAll(surface, facetI)
            {
                facets_[facetI] = surface[facetI];
                forAll(surface[facetI], k)
                    at_[surface[facetI][k]].append(facetI);
            }
        }


    // Member functions

        //- The lines in a file: a point in every row, with spaces or commas
        //- between its three numbers, and an empty row between two lines.
        //- What follows a # is for people
        static DynList<DynList<point> > read(const fileName& name)
        {
            IFstream is(name);
            if( !is.good() )
                FatalErrorInFunction
                    << "Cannot read " << name << exit(FatalError);

            DynList<DynList<point> > lines;
            bool open(false);
            for(label rowI=1;is.good();++rowI)
            {
                string row;
                is.getLine(row);
                const string::size_type note = row.find('#');
                const bool noted = note != string::npos;
                if( noted )
                    row = row.substr(0, note);
                std::replace(row.begin(), row.end(), ',', ' ');
                std::istringstream words(row);
                scalar x, y, z;
                std::string more;
                if( !(words >> x) )
                {
                    words.clear();
                    if( words >> more )
                        FatalErrorInFunction
                            << name << ", row " << rowI
                            << ": not three numbers" << exit(FatalError);
                    if( !noted )
                        open = false;
                    continue;
                }
                if( !(words >> y >> z) || (words >> more) )
                    FatalErrorInFunction
                        << name << ", row " << rowI << ": not three numbers"
                        << exit(FatalError);
                if( !open )
                    lines.append(DynList<point>());
                open = true;
                lines[lines.size()-1].append(point(x, y, z));
            }
            return lines;
        }

        //- Cut the triangles along a line
        void draw(const DynList<point>& line)
        {
            if( line.size() < 2 )
                FatalErrorInFunction
                    << "A line needs two points at least" << exit(FatalError);

            boundBox box(line[0], line[0]);
            forAll(points_, pointI)
            {
                box.min() = min(box.min(), points_[pointI]);
                box.max() = max(box.max(), points_[pointI]);
            }
            const scalar most = 0.01*box.mag();

            label last = place(line[0], most);
            for(label i=1;i<line.size();++i)
            {
                const label next = place(line[i], most);
                if( next != last )
                    follow(last, next, looks(last) + looks(next));
                last = next;
            }
        }

        const edgeSet& marked() const
        {
            return marked_;
        }

        //- The surface with the triangles as they are now
        autoPtr<triSurf> surface() const
        {
            pointField points(points_.size());
            forAll(points, pointI)
                points[pointI] = points_[pointI];
            return autoPtr<triSurf>
            (
                new triSurf(facets_, patches_, edgeLongList(), points)
            );
        }

        //- Mark the lines on a surface made here, besides what is marked, and
        //- say where one ends without dividing anything
        void mark(triSurf& surface) const
        {
            edgeLongList edges(surface.featureEdges());
            edgeSet known;
            Map<label> ends;
            forAll(edges, i)
                known.insert(edges[i]);
            forAllConstIter(edgeSet, marked_, it)
                if( known.insert(it.key()) )
                    edges.append(it.key());
            forAll(edges, i)
                for(label k=0;k<2;++k)
                {
                    if( !ends.found(edges[i][k]) )
                        ends.insert(edges[i][k], 0);
                    ++ends[edges[i][k]];
                }
            triSurfModifier(surface).featureEdgesAccess() = edges;

            forAllConstIter(edgeSet, marked_, it)
                for(label k=0;k<2;++k)
                    if( ends[it.key()[k]] == 1 )
                        Info<< "A line ends at "
                            << surface.points()[it.key()[k]]
                            << " on no other edge. Cells follow it only where"
                            << " it divides a patch in two" << endl;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
