/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::taperedBoxRefinement

Description
    Refines inside a straight box whose two ends differ in size:

        type     taperedBox;
        cellSize 0.01;
        p0       (0 0 0);     // middle of one end
        p1       (1 0 0);     // middle of the other
        side     (0 1 0);     // which way the width is measured
        size0    (0.1 0.1);   // width and height at p0
        size1    (0.4 0.3);   // and at p1

SourceFiles
    taperedBoxRefinement.C

\*---------------------------------------------------------------------------*/

#ifndef taperedBoxRefinement_H
#define taperedBoxRefinement_H

#include "objectRefinement.H"
#include "vector2D.H"
#include "point.H"

namespace Foam
{

class taperedBoxRefinement
:
    public objectRefinement
{
    point p0_, p1_;
    vector side_;
    vector2D size0_, size1_;


public:

    TypeName("taperedBox");

    taperedBoxRefinement();
    taperedBoxRefinement(const word& name, const dictionary& dict);

    virtual autoPtr<objectRefinement> clone
    (
        const taperedBoxRefinement& t
    ) const
    {
        return autoPtr<objectRefinement>(new taperedBoxRefinement(t));
    }

    bool intersectsObject(const boundBox& bb) const;

    dictionary dict(bool ignoreType = false) const;
    void write(Ostream& os) const;
    void writeDict(Ostream& os, bool subDict = true) const;
    void operator=(const dictionary& d);
    Ostream& operator<<(Ostream& os) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
