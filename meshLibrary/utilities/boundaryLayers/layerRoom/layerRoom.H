/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::layerRoom

Description
    Makes the row of cells that the layers are cut from as high as the layers
    need, where the cells above it allow that.

    The inner ends of the row's edges move away from the wall. The cells above
    share that movement: each point there moves by the mean of its neighbours'
    movements, down to nothing a few cells further in (Laplacian mesh motion;
    see Loehner and Yang, Improved ALE mesh velocities for moving bodies,
    Commun. Numer. Meth. Engng 12, 1996). Where that would make a face worse
    than the mesh check allows, the row nearby grows less.

SourceFiles
    layerRoom.C

\*---------------------------------------------------------------------------*/

#ifndef layerRoom_H
#define layerRoom_H

#include "polyMeshGen.H"
#include "edgeLongList.H"
#include "boolList.H"
#include "scalarField.H"
#include "vectorField.H"
#include "labelLongList.H"

namespace Foam
{

class layerRoom
{
    polyMeshGen& mesh_;

    //- Edges of the row, from the wall inwards, and their heights wanted.
    //- Nothing is wanted of an edge with zero
    const edgeLongList& edges_;
    const scalarField& wanted_;

    //- Edges that end and start at each point, and how much of the way it
    //- may go. For the points above, how much of their neighbours' movement
    VRWGraph edgesTo_;
    VRWGraph edgesFrom_;
    scalarField share_;

    //- Directions a boundary point may not move in, up to two. Points with
    //- more stay where they are
    List<DynList<vector, 2>> across_;
    boolList onBoundary_;
    boolList fixed_;

    //- Points that move, the nearest end of an edge to each, and the faces
    //- that change
    labelLongList moving_;
    labelList nearest_;
    boolList changed_;

    //- Wall points of the edges, and cells of the row
    boolList isStart_;
    boolList inRow_;

    pointField before_;
    vectorField move_;

    void findRow();
    void findBoundary(const bool holdWalls);
    void limitToCells();
    void findMoving();

    vector allowed(const label pointI, vector v) const;
    vector moveOfEnd(const label pointI, const vector& mean) const;
    void spread();
    void apply();

    //- Would the lowest or highest layer above this wall face have a face
    //- that points inwards
    bool splitsBadly(const label faceI) const;

    //- How far a face is from what the mesh check allows: 1 is the limit
    scalarField faults() const;

    //- Add the neighbours of these points, a number of times
    void grow
    (
        labelLongList& found,
        const label nRings,
        const bool onlyEnds
    ) const;

    //- Let the row grow less near these faces, and move the points of their
    //- cells less when that has not been enough
    void holdBack(const labelLongList& bad, const label round);

public:

    layerRoom
    (
        polyMeshGen& mesh,
        const edgeLongList& edges,
        const scalarField& wanted,
        const bool holdWalls
    );

    //- Move the points
    void make();
};

} // End namespace Foam

#endif

// ************************************************************************* //
