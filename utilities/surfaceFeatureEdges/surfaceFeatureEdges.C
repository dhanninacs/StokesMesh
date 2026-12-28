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
    Finds feature edges and corners of a triangulated surface

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "IFstream.H"
#include "fileName.H"
#include "triSurf.H"
#include "OFstream.H"
#include "OSspecific.H"
#include "demandDrivenData.H"
#include <cstdlib>
#include <sstream>

#include "triSurfaceDetectFeatureEdges.H"
#include "triSurfacePatchManipulator.H"
#include "triSurfModifier.H"
#include "boolList.H"
#include "HashSet.H"
#include "DynList.H"
#include "drawnLines.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
// Main program:
using namespace Foam;

//- Take marked edges off the surface that are no real corners: those inside
//- the patches named in smooth, and groups of joined edges that are shorter
//- in all than shortest. An edge between two patches always stays.
void dropFalseEdges
(
    triSurf& surface,
    const HashSet<word>& smooth,
    const scalar shortest
)
{
    const pointField& points = surface.points();
    const VRWGraph& pointEdges = surface.pointEdges();
    const edgeLongList& edges = surface.edges();
    const VRWGraph& edgeFacets = surface.edgeFacets();
    const geometricSurfacePatchList& patches = surface.patches();

    HashSet<word> known;
    forAll(patches, patchI)
        known.insert(patches[patchI].name());
    forAllConstIter(HashSet<word>, smooth, it)
    {
        if( !known.found(it.key()) )
            FatalErrorInFunction
                << "The surface has no patch " << it.key()
                << ". It has " << known.sortedToc() << exit(FatalError);
    }

    //- the marked edges, by their number among all edges
    labelLongList numberOf(edges.size(), -1);
    const edgeLongList& marked = surface.featureEdges();
    boolList keep(marked.size(), true);
    boolList border(marked.size(), false);
    label nSmooth(0), nShort(0), nGroups(0);
    forAll(marked, i)
    {
        const edge& e = marked[i];
        forAllRow(pointEdges, e.start(), peI)
        {
            const label eI = pointEdges(e.start(), peI);
            if( edges[eI] == e )
                numberOf[eI] = i;
        }
    }
    forAll(numberOf, eI)
    {
        const label i = numberOf[eI];
        if( i < 0 )
            continue;
        if( edgeFacets.sizeOfRow(eI) != 2 )
        {
            border[i] = true;
            continue;
        }
        const label patch = surface[edgeFacets(eI, 0)].region();
        border[i] = patch != surface[edgeFacets(eI, 1)].region();
        if( !border[i] && smooth.found(patches[patch].name()) )
        {
            keep[i] = false;
            ++nSmooth;
        }
    }

    //- groups of joined edges, by the points they share
    boolList done(marked.size(), false);
    forAll(marked, first)
    {
        if( done[first] || !keep[first] || shortest <= 0.0 )
            continue;

        DynList<label> group;
        group.append(first);
        done[first] = true;
        scalar length(0.0);
        bool atBorder(false);
        for(label at=0;at<group.size();++at)
        {
            const edge& e = marked[group[at]];
            length += e.mag(points);
            atBorder = atBorder || border[group[at]];
            for(label end=0;end<2;++end)
            {
                forAllRow(pointEdges, e[end], peI)
                {
                    const label next = numberOf[pointEdges(e[end], peI)];
                    if( next < 0 || done[next] || !keep[next] )
                        continue;
                    done[next] = true;
                    group.append(next);
                }
            }
        }

        if( length < shortest && !atBorder )
        {
            forAll(group, i)
                keep[group[i]] = false;
            nShort += group.size();
            ++nGroups;
        }
    }

    edgeLongList kept;
    forAll(marked, i)
    {
        if( keep[i] )
            kept.append(marked[i]);
    }
    triSurfModifier(surface).featureEdgesAccess() = kept;

    Info << "Kept " << kept.size() << " sharp edges; left out " << nSmooth
         << " in smooth patches and " << nShort << " in " << nGroups
         << " groups shorter than " << shortest << endl;
}


int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::validArgs.clear();
    argList::validArgs.append("input surface file");
    argList::validArgs.append("output surface file");
    argList::validOptions.insert("angle", "scalar");
    argList::validOptions.insert("smooth", "patches with commas between");
    argList::validOptions.insert("shortest", "length");
    argList::validOptions.insert("lines", "file");
    argList args(argc, argv);

    fileName inFileName(args.args()[1]);
    fileName outFileName(args.args()[2]);

    if (outFileName == inFileName)
    {
        FatalErrorIn(args.executable())
            << "Output file " << outFileName
            << " would overwrite the input file."
            << exit(FatalError);
    }

    scalar tol(45.0);
    if( args.options().found("angle") )
    {
        const scalar ang = readScalar(IStringStream(args.options()["angle"])());
        tol = ang;
    }
    else
    {
        Info << "Using 45 deg as default angle!" << endl;
    }

    autoPtr<triSurf> surfacePtr(new triSurf(inFileName));
    autoPtr<drawnLines> linesPtr;
    if( args.options().found("lines") )
    {
        const DynList<DynList<point> > lines =
            drawnLines::read(fileName(args.options()["lines"]));
        const label before = surfacePtr().size();
        linesPtr.reset(new drawnLines(surfacePtr()));
        forAll(lines, i)
            linesPtr().draw(lines[i]);
        surfacePtr = linesPtr().surface();
        Info << "Drew " << lines.size() << " lines, "
             << linesPtr().marked().size() << " edges long: " << before
             << " triangles became " << surfacePtr().size() << endl;
    }
    triSurf& originalSurface = surfacePtr();

    triSurfaceDetectFeatureEdges edgeDetector(originalSurface, tol);
    edgeDetector.detectFeatureEdges();

    HashSet<word> smooth;
    if( args.options().found("smooth") )
    {
        string names(args.options()["smooth"]);
        names.replaceAll(",", " ");
        IStringStream is("(" + names + ")");
        smooth = HashSet<word>(wordList(is));
    }
    scalar shortest(0.0);
    if( args.options().found("shortest") )
        shortest = readScalar(IStringStream(args.options()["shortest"])());
    if( smooth.size() || shortest > 0.0 )
        dropFalseEdges(originalSurface, smooth, shortest);
    if( linesPtr.valid() )
        linesPtr().mark(originalSurface);

    if( outFileName.ext() == "fms" || outFileName.ext() == "FMS" )
    {
        Info << "Writing : " << outFileName << endl;
        originalSurface.writeSurface(outFileName);
    }
    else
    {
        triSurfacePatchManipulator manipulator(originalSurface);
        const triSurf* newSurfPtr = manipulator.surfaceWithPatches();

        Info << "Writing : " << outFileName << endl;
        newSurfPtr->writeSurface(outFileName);

        deleteDemandDrivenData(newSurfPtr);
    }

    Info << "End\n" << endl;

    return 0;
}


// ************************************************************************* //
