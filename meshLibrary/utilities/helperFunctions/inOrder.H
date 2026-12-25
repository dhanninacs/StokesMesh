/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Description
    Puts labels that several threads collected into ascending order.

    Threads add to a shared list or set in whatever order they get there. A
    later loop then visits, and adds up, the same labels in another order
    each time the program runs, and the meshes drift apart.

\*---------------------------------------------------------------------------*/

#ifndef inOrder_H
#define inOrder_H

#include "HashSet.H"
#include "labelList.H"
#include "labelLongList.H"
#include "SortableList.H"

namespace Foam
{

namespace help
{

//- A set visits its labels in an order that depends on how they went in
inline void inOrder(labelHashSet& set)
{
    const labelList labels = set.sortedToc();
    set.clear();
    forAll(labels, i)
        set.insert(labels[i]);
}

inline void inOrder(labelLongList& list)
{
    labelList labels(list.size());
    forAll(labels, i)
        labels[i] = list[i];
    sort(labels);
    forAll(labels, i)
        list[i] = labels[i];
}

} // End namespace help

} // End namespace Foam

#endif

// ************************************************************************* //
