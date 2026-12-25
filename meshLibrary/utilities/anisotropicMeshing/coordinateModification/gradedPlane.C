/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "gradedPlane.H"
#include "addToRunTimeSelectionTable.H"
#include "plane.H"
#include "Switch.H"

namespace Foam
{

defineTypeNameAndDebug(gradedPlane, 0);
addToRunTimeSelectionTable(coordinateModification, gradedPlane, dictionary);

gradedPlane::gradedPlane()
:
    coordinateModification(),
    origin_(vector::zero),
    normal_(0, 0, 1),
    factor_(1),
    kept_(0),
    grading_(0),
    bothSides_(false)
{}

gradedPlane::gradedPlane(const word& name, const dictionary& dict)
:
    coordinateModification(name, dict)
{
    this->operator=(dict);
}

// The thickness f goes from factor to one, linearly over the grading. A step
// ds in the part is ds/f in the space the cells are cubes in

scalar gradedPlane::stretched(const scalar s) const
{
    const scalar a = mag(s);
    if( s < 0 && !bothSides_ )
        return s;

    scalar x = Foam::min(a, kept_)/factor_;
    if( a > kept_ )
    {
        const scalar in = Foam::min(a - kept_, grading_);
        const scalar rise = (1.0 - factor_)/Foam::max(grading_, VSMALL);
        if( mag(1.0 - factor_) > 1e-10 && grading_ > VSMALL )
            x += Foam::log(1.0 + rise*in/factor_)/rise;
        else
            x += in;
        x += Foam::max(a - kept_ - grading_, 0.0);
    }
    return s < 0 ? -x : x;
}

scalar gradedPlane::original(const scalar x) const
{
    const scalar a = mag(x);
    if( x < 0 && !bothSides_ )
        return x;

    const scalar xKept = kept_/factor_;
    scalar s = Foam::min(a, xKept)*factor_;
    if( a > xKept )
    {
        const scalar rise = (1.0 - factor_)/Foam::max(grading_, VSMALL);
        const bool graded = mag(1.0 - factor_) > 1e-10 && grading_ > VSMALL;
        const scalar xGrading =
            graded ? Foam::log(1.0/factor_)/rise : grading_;
        const scalar in = Foam::min(a - xKept, xGrading);
        s += graded ? factor_*(Foam::exp(rise*in) - 1.0)/rise : in;
        s += Foam::max(a - xKept - xGrading, 0.0);
    }
    return x < 0 ? -s : s;
}

vector gradedPlane::displacement(const point& p) const
{
    const scalar s = (p - origin_) & normal_;
    return (stretched(s) - s)*normal_;
}

vector gradedPlane::backwardDisplacement(const point& p) const
{
    const scalar x = (p - origin_) & normal_;
    return (original(x) - x)*normal_;
}

void gradedPlane::boundingPlanes(PtrList<plane>& planes) const
{
    const scalar reach = kept_ + grading_;
    planes.setSize(2);
    planes.set
    (
        0,
        new plane(origin_ - (bothSides_ ? reach : 0.0)*normal_, normal_)
    );
    planes.set(1, new plane(origin_ + reach*normal_, normal_));
}

dictionary gradedPlane::dict(bool) const
{
    dictionary d;
    d.add("type", type());
    d.add("origin", origin_);
    d.add("normal", normal_);
    d.add("scalingFactor", factor_);
    d.add("scalingDistance", kept_);
    d.add("gradingDistance", grading_);
    d.add("bothSides", bothSides_);
    return d;
}

void gradedPlane::write(Ostream& os) const
{
    os << dict();
}

void gradedPlane::writeDict(Ostream& os, bool subDict) const
{
    if( subDict )
        os << indent << token::BEGIN_BLOCK << incrIndent << nl;
    dict().write(os, false);
    if( subDict )
        os << decrIndent << indent << token::END_BLOCK << endl;
}

void gradedPlane::operator=(const dictionary& d)
{
    origin_ = point(d.lookup("origin"));
    normal_ = vector(d.lookup("normal"));
    factor_ = readScalar(d.lookup("scalingFactor"));
    kept_ = readScalar(d.lookup("scalingDistance"));
    grading_ = d.lookupOrDefault<scalar>("gradingDistance", 0.0);
    bothSides_ = d.lookupOrDefault<Switch>("bothSides", false);

    if( mag(normal_) < VSMALL || factor_ <= 0 || kept_ < 0 || grading_ < 0 )
    {
        FatalIOErrorInFunction(d)
            << "gradedPlane needs a normal, a scalingFactor above zero and "
            << "distances of zero or more" << exit(FatalIOError);
    }
    normal_ /= mag(normal_);
}

Ostream& gradedPlane::operator<<(Ostream& os) const
{
    write(os);
    return os;
}

} // End namespace Foam

// ************************************************************************* //
