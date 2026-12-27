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

Class
    volumeOptimizer

Description
    Mesh smoothing without any topological changes. The vertex is put into
    location which minimises the objective function.

SourceFiles
    volumeOptimizer.C

\*---------------------------------------------------------------------------*/

#ifndef volumeOptimizer_H
#define volumeOptimizer_H

#include "simplexSmoother.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declarations
class partTetMeshSimplex;

/*---------------------------------------------------------------------------*\
                    Class volumeOptimizer Declaration
\*---------------------------------------------------------------------------*/

//- class for volume optimizer
class volumeOptimizer
:
    public simplexSmoother
{
    // Private static data
        //- direction vectors for divide and conquer algorithm
        static const vector dirVecs[8];

        //- relative error allowed for in an estimate. The real one is 5e-10
        static const scalar estimateError;

        //- estimates above this are not relied on
        static const scalar largestEstimate;

    // Private data
        //- the side of a tet away from the moving point, and the vector its
        //- volume follows from. They stay the same while the point moves
        struct farSide
        {
            point a, b, c;
            vector normal;
        };

        //- a place for the point and the functional there: an estimate, which
        //- settles most comparisons, and the value, found when it is needed
        struct trial
        {
            point position;
            scalar estimate;
            mutable scalar value;
            mutable bool hasValue;
        };

        DynList<farSide, 128> farSides_;

        //- volumes and squared lengths of the tets at the places last tried
        mutable DynList<scalar, 1024> volume_;
        mutable DynList<scalar, 1024> lengthSqr_;

    // Private member functions
        //- collect the sides that do not move
        void calculateFarSides();

        //- find the volumes and lengths of the tets with the point at each of
        //- N places, and the value of K there
        template<int N>
        void measureTets(const trial (&places)[N], scalar (&K)[N]) const;

        //- estimate the functional at N places, without calling pow
        template<int N>
        void estimateFunc(trial (&places)[N]) const;

        //- try the point at the given place
        trial tryPlace(const point&) const;

        //- functional at the given place
        scalar evaluateFunc(const trial&) const;

        //- is the functional smaller at the first place than at the second?
        bool isSmaller(const trial&, const trial&) const;

        //- is the change between two places, relative to the value at the
        //- third, below the tolerance?
        bool isConverged
        (
            const trial& before,
            const trial& after,
            const trial& reference,
            const scalar tol
        ) const;

        //- evaluate gradients of the functional
        void evaluateGradientsExact(vector&, tensor&) const;

        //- optimize position using a divide and conquer algorithm
        trial optimiseDivideAndConquer(const scalar tol);

        //- optimise using the steepest descent
        trial optimiseSteepestDescent(const scalar tol);

    public:

    // Constructor
        //- construct from partTetMeshSimplex
        volumeOptimizer(partTetMeshSimplex& simplex);

    // Destructor
        ~volumeOptimizer();

    // Member functions
        //- find the best position for the node
        void optimizeNodePosition(const scalar tol = 0.001);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
