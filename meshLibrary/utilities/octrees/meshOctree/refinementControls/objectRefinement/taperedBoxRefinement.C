/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

\*---------------------------------------------------------------------------*/

#include "taperedBoxRefinement.H"
#include "addToRunTimeSelectionTable.H"
#include "boundBox.H"

namespace Foam
{

defineTypeNameAndDebug(taperedBoxRefinement, 0);
addToRunTimeSelectionTable(objectRefinement, taperedBoxRefinement, dictionary);

taperedBoxRefinement::taperedBoxRefinement()
:
    objectRefinement(),
    p0_(vector::zero),
    p1_(1, 0, 0),
    side_(0, 1, 0),
    size0_(0, 0),
    size1_(0, 0)
{}

taperedBoxRefinement::taperedBoxRefinement
(
    const word& name,
    const dictionary& dict
)
:
    objectRefinement(name, dict)
{
    this->operator=(dict);
}

bool taperedBoxRefinement::intersectsObject(const boundBox& bb) const
{
    const point c = 0.5*(bb.min() + bb.max());
    const vector axis = p1_ - p0_;
    const scalar t = ((c - p0_) & axis)/magSqr(axis);
    if( t < 0 || t > 1 )
        return false;

    const vector up = (axis ^ side_)/mag(axis);
    const vector out = c - (p0_ + t*axis);
    const vector2D size = (1 - t)*size0_ + t*size1_;
    return mag(out & side_) <= 0.5*size.x() && mag(out & up) <= 0.5*size.y();
}

dictionary taperedBoxRefinement::dict(bool) const
{
    dictionary d;
    if( additionalRefinementLevels() == 0 && cellSize() >= 0.0 )
        d.add("cellSize", cellSize());
    else
        d.add("additionalRefinementLevels", additionalRefinementLevels());
    d.add("type", type());
    d.add("p0", p0_);
    d.add("p1", p1_);
    d.add("side", side_);
    d.add("size0", size0_);
    d.add("size1", size1_);
    return d;
}

void taperedBoxRefinement::write(Ostream& os) const
{
    os << dict();
}

void taperedBoxRefinement::writeDict(Ostream& os, bool subDict) const
{
    if( subDict )
        os << indent << token::BEGIN_BLOCK << incrIndent << nl;
    dict().write(os, false);
    if( subDict )
        os << decrIndent << indent << token::END_BLOCK << endl;
}

void taperedBoxRefinement::operator=(const dictionary& d)
{
    p0_ = point(d.lookup("p0"));
    p1_ = point(d.lookup("p1"));
    side_ = vector(d.lookup("side"));
    size0_ = vector2D(d.lookup("size0"));
    size1_ = vector2D(d.lookup("size1"));

    const vector axis = p1_ - p0_;
    if( mag(axis) > VSMALL )
        side_ -= (side_ & axis)*axis/magSqr(axis);
    if( mag(axis) < VSMALL || mag(side_) < VSMALL )
    {
        FatalIOErrorInFunction(d)
            << "taperedBox needs two different ends, and a side that is not "
            << "along the line between them" << exit(FatalIOError);
    }
    side_ /= mag(side_);
}

Ostream& taperedBoxRefinement::operator<<(Ostream& os) const
{
    write(os);
    return os;
}

} // End namespace Foam

// ************************************************************************* //
