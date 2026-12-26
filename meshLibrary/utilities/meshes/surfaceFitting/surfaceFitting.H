/*---------------------------------------------------------------------------*\
    StokesMesh, based on cfMesh.

    This file is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License as published by the Free
    Software Foundation, either version 3 of the License, or (at your option)
    any later version.

Class
    surfaceFitting

Description
    How the outer points of the mesh go to the surface, from the meshDict:

        surfaceFitting
        {
            passes       3;    // smoothed moves towards it before the last one
            step         0.5;  // share of the way in each of them
            largestMove  0.3;  // and no further than this share of a cell
            smoothing    5;    // rounds of smoothing on the surface afterwards
        }

    Every entry may be left out, and is then what the mesher always did.

\*---------------------------------------------------------------------------*/

#ifndef surfaceFitting_H
#define surfaceFitting_H

#include "dictionary.H"

namespace Foam
{

struct surfaceFitting
{
    label passes;
    scalar step;
    scalar largestMove;
    label smoothing;

    surfaceFitting(const dictionary& meshDict, const label passesBefore)
    :
        passes(passesBefore),
        step(0.5),
        largestMove(VGREAT),
        smoothing(5)
    {
        if( !meshDict.isDict("surfaceFitting") )
            return;

        const dictionary& d = meshDict.subDict("surfaceFitting");
        passes = d.lookupOrDefault<label>("passes", passes);
        step = d.lookupOrDefault<scalar>("step", step);
        largestMove = d.lookupOrDefault<scalar>("largestMove", largestMove);
        smoothing = d.lookupOrDefault<label>("smoothing", smoothing);

        if
        (
            passes < 0 || passes > 100 || smoothing < 0 || smoothing > 100
         || step <= 0 || step > 1 || largestMove <= 0
        )
            FatalIOErrorInFunction(d)
                << "passes and smoothing are 0 to 100, step is above 0 and at"
                << " most 1, and largestMove is above 0" << exit(FatalIOError);

        Info << "Surface fitting: " << passes << " passes, step " << step
             << ", " << smoothing << " rounds of smoothing" << endl;
    }
};

} // End namespace Foam

#endif
