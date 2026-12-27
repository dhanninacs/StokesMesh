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

Application
    testVolumeOptimizer

Description
    Moves points with volumeOptimizer and with the same method written plainly,
    which evaluates the functional in full at every place it tries. The points
    must end at the same place to the last bit, and volumeOptimizer must need
    less than two thirds of the time.

\*---------------------------------------------------------------------------*/

#include "volumeOptimizer.H"
#include "partTetMeshSimplex.H"
#include "tetrahedron.H"
#include "triangle.H"
#include "tensor.H"

#include <ctime>
#include <iostream>
#include <random>

namespace Foam
{

//- the method without any short cuts
class plainOptimizer
:
    public simplexSmoother
{
    scalar evaluateFunc() const;
    scalar evaluateStabilisationFactor() const;
    void evaluateGradientsExact(vector&, tensor&) const;
    scalar optimiseDivideAndConquer(const scalar tol);
    scalar optimiseSteepestDescent(const scalar tol);

public:

    plainOptimizer(partTetMeshSimplex& simplex)
    :
        simplexSmoother(simplex)
    {}

    void optimizeNodePosition(const scalar tol);
};

static const vector dirVecs[8] =
{
    vector(-1.0, -1.0, -1.0),
    vector(1.0, -1.0, -1.0),
    vector(-1.0, 1.0, -1.0),
    vector(1.0, 1.0, -1.0),
    vector(-1.0, -1.0, 1.0),
    vector(1.0, -1.0, 1.0),
    vector(-1.0, 1.0, 1.0),
    vector(1.0, 1.0, 1.0)
};

scalar plainOptimizer::evaluateFunc() const
{
    const scalar K = evaluateStabilisationFactor();

    scalar func(0.0);

    forAll(tets_, tetI)
    {
        const partTet& pt = tets_[tetI];
        const tetrahedron<point, point> tet
        (
            points_[pt.a()],
            points_[pt.b()],
            points_[pt.c()],
            points_[pt.d()]
        );

        const scalar LSqrTri
        (
            magSqr(tet.d() - tet.a()) +
            magSqr(tet.d() - tet.b()) +
            magSqr(tet.d() - tet.c())
        );

        const scalar Vtri = tet.mag();
        const scalar stab = sqrt(sqr(Vtri) + K);
        const scalar Vstab = 0.5 * (Vtri + stab);

        func += LSqrTri / pow(Vstab, 2./3.);
    }

    return func;
}

scalar plainOptimizer::evaluateStabilisationFactor() const
{
    scalar K = 0.0;

    scalar Vmin(VGREAT), LSqMax(0.0);

    forAll(tets_, tetI)
    {
        const partTet& pt = tets_[tetI];
        const tetrahedron<point, point> tet
        (
            points_[pt.a()],
            points_[pt.b()],
            points_[pt.c()],
            points_[pt.d()]
        );

        const scalar Vtri = tet.mag();

        Vmin = Foam::min(Vmin, Vtri);

        const scalar LSqrTri
        (
            magSqr(tet.d() - tet.a()) +
            magSqr(tet.d() - tet.b()) +
            magSqr(tet.d() - tet.c())
        );

        LSqMax = Foam::max(LSqMax, LSqrTri);
    }

    if( Vmin < SMALL * LSqMax )
        K = SMALL * LSqMax;

    return K;
}

void plainOptimizer::evaluateGradientsExact
(
    vector& gradF,
    tensor& gradGradF
) const
{
    gradF = vector::zero;
    gradGradF = tensor::zero;
    label nDegenerateTets = 0;

    const scalar K = evaluateStabilisationFactor();

    tensor gradGradLsq(tensor::zero);
    gradGradLsq.xx() = 6.0;
    gradGradLsq.yy() = 6.0;
    gradGradLsq.zz() = 6.0;

    const point& p = points_[pointI_];

    const scalar C = 2./3. * pow(0.5, 2./3.);
    const scalar C1 = C / 3.;

    forAll(tets_, tetI)
    {
        const partTet& pt = tets_[tetI];
        const tetrahedron<point, point> tet
        (
            points_[pt.a()],
            points_[pt.b()],
            points_[pt.c()],
            points_[pt.d()]
        );

        //- calculate the gradient of the volume
        const vector gradV
        (
            (1.0/6.0) *
            (
                (tet.b() - tet.a()) ^
                (tet.c() - tet.a())
            )
        );

        //- calculate the Frobenius norm
        const scalar LSqrTri
        (
            magSqr(tet.d() - tet.a()) +
            magSqr(tet.d() - tet.b()) +
            magSqr(tet.d() - tet.c())
        );

        //- calculate the volume of the tetrahedron
        const scalar Vtri = tet.mag();

        //- calculate the stabilisation factor for the volume
        const scalar stab = sqrt(sqr(Vtri) + K);

        //- evaluate the stabilised volume
        const scalar Vs = 0.5 * (Vtri + stab);

        if( Vs < VSMALL )
        {
            // Degenerate tet: zero or negative stabilised volume.
            // Skip gradient contribution and report after the tet loop.
            ++nDegenerateTets;
            continue;
        }

        //- calculate the gradient of the stabilisation volume
        const vector gradStab = Vtri * gradV / stab;

        //- calculate the gradient of the Frobenius norm
        const vector gradLsq = 2. * (3. * p - tet.a() - tet.b() - tet.c());

        //- calculate the gradient of the stabilised volume
        const vector gradVs = 0.5 * (gradV + gradStab);

        //- calculate the gradient of the functional
        const scalar Vs13 = pow(2. * Vs, 1./3.);
        const scalar Vstab = pow(Vs, 2./3.);
        const scalar sqrVstab = sqr(Vstab);
        const vector gradVstab = C * (2. * gradVs) / Vs13;

        gradF += gradLsq / Vstab - LSqrTri * gradVstab / sqrVstab;

        //- calculate the second gradient of the stabilisation volume
        const tensor gradGradStab =
            (gradV * gradV) / stab -
            sqr(Vtri) * (gradV * gradV) / pow(stab, 3);

        //- calculate the second gradient of the stabilised volume

        const tensor gradGradVstab =
            C * (gradGradStab / Vs13) -
            C1 * 4. * (gradVs * gradVs) / pow(Vs13, 4);

        //- calculate the second gradient
        gradGradF +=
            gradGradLsq / Vstab -
            twoSymm(gradLsq * (gradVstab / sqrVstab)) -
            LSqrTri * gradGradVstab / sqrVstab +
            2.0 * LSqrTri * (gradVstab * gradVstab) / (sqrVstab * Vstab);
    }
}

scalar plainOptimizer::optimiseDivideAndConquer(const scalar tol)
{
    point& pOpt = points_[pointI_];

    pOpt = 0.5 * (bb_.max() + bb_.min());
    point currCentre = pOpt;
    scalar dx = (bb_.max().x() - bb_.min().x()) / 2.0;
    scalar dy = (bb_.max().y() - bb_.min().y()) / 2.0;
    scalar dz = (bb_.max().z() - bb_.min().z()) / 2.0;

    label iter(0);

    //- find the value of the functional in the centre of the bnd box
    scalar funcBefore, funcAfter(evaluateFunc());

    do
    {
        funcBefore = funcAfter;

        funcAfter = VGREAT;
        point minCentre(vector::zero);

        for(label i=0;i<8;++i)
        {
            pOpt.x() = currCentre.x() + 0.5 * dirVecs[i].x() * dx;
            pOpt.y() = currCentre.y() + 0.5 * dirVecs[i].y() * dy;
            pOpt.z() = currCentre.z() + 0.5 * dirVecs[i].z() * dz;

            const scalar func = evaluateFunc();

            if( func < funcAfter )
            {
                minCentre = pOpt;
                funcAfter = func;
            }
        }

        //- set the centre with the minimum value
        //- as the centre for future search
        currCentre = minCentre;
        pOpt = minCentre;

        //- halve the search range
        dx *= 0.5;
        dy *= 0.5;
        dz *= 0.5;

        //- calculate the tolerence
        const scalar t = mag(funcAfter - funcBefore) / funcAfter;


        if( t < tol )
            break;
    } while( ++iter < 10 );

    return funcAfter;
}

scalar plainOptimizer::optimiseSteepestDescent(const scalar tol)
{
    label iter(0);

    point& p = points_[pointI_];


    vector gradF;
    vector disp(vector::zero);
    tensor gradGradF;
    point pOrig;

    scalar funcBefore, funcAfter(evaluateFunc());

    bool finished;
    do
    {
        finished = false;
        pOrig = p;
        funcBefore = funcAfter;

        evaluateGradientsExact(gradF, gradGradF);

        const scalar determinant = Foam::det(gradGradF);
        if( determinant > SMALL )
        {
            disp = (inv(gradGradF, determinant) & gradF);

            p -= disp;

            funcAfter = evaluateFunc();


            scalar relax(0.8);
            label nLoops(0);

            while( funcAfter > funcBefore )
            {
                p = pOrig - relax * disp;
                relax *= 0.5;
                funcAfter = evaluateFunc();

                if( funcAfter < funcBefore )
                    continue;

                if( ++nLoops == 5 )
                {
                    //- it seems that this direction is wrong, stop the loop
                    p = pOrig;
                    disp = vector::zero;
                    finished = true;
                    funcAfter = funcBefore;
                }
            }

            if( mag(funcBefore - funcAfter) / funcBefore < tol )
                finished = true;
        }
        else
        {
            //- move in random direction
            //- this is usually needed to move the point off the zero volume
            disp = vector::zero;
            forAll(tets_, tetI)
            {
                const partTet& tet = tets_[tetI];
                const scalar Vtri = tet.mag(points_);

                if( Vtri < SMALL )
                {
                    triangle<point, point> tri
                    (
                        points_[tet.a()],
                        points_[tet.b()],
                        points_[tet.c()]
                    );

                    vector n = tri.normal();
                    const scalar d = mag(n);

                    if( d > VSMALL )
                        disp += 0.01 * (n / d);
                }
            }

            p += disp;
            funcAfter = evaluateFunc();
        }
    } while( (++iter < 10) && !finished );


    return funcAfter;
}

void plainOptimizer::optimizeNodePosition(const scalar tol)
{
    point& p = points_[pointI_];

    if( !bb_.contains(p) )
        p = 0.5 * (bb_.max() + bb_.min());

    const scalar scale = 1.0 / bb_.mag();
    forAll(points_, pI)
        points_[pI] *= scale;
    bb_.min() *= scale;
    bb_.max() *= scale;

    //- find the optimum using divide and conquer
    const scalar func = optimiseDivideAndConquer(tol);
    const point copyP = p;

    //- check if the location can be improved using the steepest descent
    const scalar funcAfter = optimiseSteepestDescent(tol);

    if( funcAfter > func )
        p = copyP;

    //- scale back to the original size
    forAll(points_, pI)
        points_[pI] /= scale;
    bb_.min() /= scale;
    bb_.max() /= scale;
}

//- tets round a point inside a ball of triangles. The later ones are more
//- distorted, so that many tets are flat or inside out
class ball
{
    DynList<point, 128> points_;
    DynList<partTet, 128> tets_;

public:

    ball(const label i, std::mt19937_64& random)
    {
        const label nAround = 4 + i%6;
        const label nRings = 2 + i%3;
        const scalar noise = 0.35*(i%5);
        const scalar size = Foam::pow(scalar(10), -scalar(i%4));
        const scalar height = i%7 == 0 ? 1e-6 : i%7 == 1 ? 0.02 : 1.0;

        std::uniform_real_distribution<double> shift(-noise, noise);

        auto add = [&](const scalar x, const scalar y, const scalar z)
        {
            const scalar sx = shift(random);
            const scalar sy = shift(random);
            const scalar sz = shift(random);
            points_.append
            (
                size*point(3.0 + x + sx, y + sy, height*(z + sz))
            );
        };

        add(0, 0, 1);
        add(0, 0, -1);
        for(label r=1;r<=nRings;++r)
            for(label a=0;a<nAround;++a)
            {
                const scalar polar = M_PI*r/(nRings + 1);
                const scalar angle = 2.0*M_PI*a/nAround;
                add
                (
                    Foam::sin(polar)*Foam::cos(angle),
                    Foam::sin(polar)*Foam::sin(angle),
                    Foam::cos(polar)
                );
            }
        const label centre = points_.size();
        add(0.2, 0.1, 0);

        auto at = [&](const label r, const label a)
        {
            return 2 + (r - 1)*nAround + a%nAround;
        };
        auto tet = [&](const label a, const label b, const label c)
        {
            tets_.append(partTet(a, c, b, centre));
        };

        for(label a=0;a<nAround;++a)
        {
            tet(0, at(1, a), at(1, a+1));
            tet(1, at(nRings, a+1), at(nRings, a));
            for(label r=1;r<nRings;++r)
            {
                tet(at(r, a), at(r+1, a), at(r+1, a+1));
                tet(at(r, a), at(r+1, a+1), at(r, a+1));
            }
        }
    }

    template<class Optimizer>
    point optimise(double& seconds) const
    {
        partTetMeshSimplex simplex(points_, tets_, points_.size() - 1);

        const std::clock_t start = std::clock();
        Optimizer(simplex).optimizeNodePosition(1e-5);
        seconds += double(std::clock() - start)/CLOCKS_PER_SEC;

        return simplex.centrePoint();
    }
};

} // End namespace Foam

using namespace Foam;

int main()
{
    std::mt19937_64 random(7);
    const label nPoints = 10000;
    label nDifferent = 0;
    double plain = 0.0, fast = 0.0;

    for(label i=0;i<nPoints;++i)
    {
        const ball b(i, random);
        const point expected = b.optimise<plainOptimizer>(plain);
        const point found = b.optimise<volumeOptimizer>(fast);

        if( found != expected )
            ++nDifferent;
    }

    std::cout << nDifferent << " of " << nPoints << " points differ, "
        << fast << " s against " << plain << " s written plainly" << std::endl;

    const bool ok = nDifferent == 0 && fast < 2.0/3.0*plain;
    std::cout << (ok ? "OK" : "FAILED") << std::endl;

    return ok ? 0 : 1;
}

// ************************************************************************* //
