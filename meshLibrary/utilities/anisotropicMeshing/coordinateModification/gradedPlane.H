/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::gradedPlane

Description
    Makes cells thinner next to a plane, on one side of it or on both, with a
    gradual change back to full size:

        type            gradedPlane;
        origin          (0 0 0);
        normal          (0 0 1);
        scalingFactor   0.25;  // thickness next to the plane, over full size
        scalingDistance 0.02;  // how far that thickness is kept
        gradingDistance 0.1;   // over which it returns to full size
        bothSides       yes;

SourceFiles
    gradedPlane.C

\*---------------------------------------------------------------------------*/

#ifndef gradedPlane_H
#define gradedPlane_H

#include "coordinateModification.H"

namespace Foam
{

class gradedPlane
:
    public coordinateModification
{
    point origin_;
    vector normal_;
    scalar factor_;
    scalar kept_;
    scalar grading_;
    bool bothSides_;

    //- distance from the plane in the space the cells are cubes in
    scalar stretched(const scalar s) const;

    //- and back again
    scalar original(const scalar x) const;


public:

    TypeName("gradedPlane");

    gradedPlane();
    gradedPlane(const word& name, const dictionary& dict);

    virtual autoPtr<coordinateModification> clone(const gradedPlane& g) const
    {
        return autoPtr<coordinateModification>(new gradedPlane(g));
    }

    virtual point origin() const { return origin_; }
    virtual void translateAndModifyObject(const vector& v) { origin_ += v; }
    virtual vector displacement(const point& p) const;
    virtual vector backwardDisplacement(const point& p) const;
    virtual bool combiningPossible() const { return true; }
    virtual void boundingPlanes(PtrList<plane>& planes) const;

    dictionary dict(bool ignoreType = false) const;
    void write(Ostream& os) const;
    void writeDict(Ostream& os, bool subDict = true) const;
    void operator=(const dictionary& d);
    Ostream& operator<<(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
