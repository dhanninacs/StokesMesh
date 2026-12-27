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

\*---------------------------------------------------------------------------*/

#include "demandDrivenData.H"
#include "volumeOptimizer.H"
#include "tetrahedron.H"

#include <cstdint>
#include <cstring>

# ifdef __SSE2__
#include <emmintrin.h>
# endif

//#define DEBUGSmooth

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- x^(-2/3) of N numbers, within 5e-10 of the value. The bits of a number are
//- close to its logarithm: they give a first guess of x^(-1/3), which Newton
//- steps improve
template<int N>
static inline void estimateInverse23(const double (&x)[N], double (&result)[N])
{
    float xf[N], r[N];
    uint32_t bits[N];

    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
        xf[k] = float(x[k] > 1e-30 ? x[k] : 1e-30);

    std::memcpy(bits, xf, sizeof(bits));
    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
        bits[k] = 0x54a2148eu - bits[k] / 3u;
    std::memcpy(r, bits, sizeof(r));

    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
    {
        r[k] *= (4.0f - xf[k] * r[k] * r[k] * r[k]) * (1.0f/3.0f);
        r[k] *= (4.0f - xf[k] * r[k] * r[k] * r[k]) * (1.0f/3.0f);
    }

    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
    {
        double d = r[k];
        d *= (4.0 - x[k] * d * d * d) * (1.0/3.0);
        result[k] = d * d;
    }
}

//- square roots, two at a time where the processor can
template<int N>
static inline void squareRoots(double (&x)[N])
{
    int k = 0;

    # ifdef __SSE2__
    for(;k+1<N;k+=2)
        _mm_storeu_pd(x + k, _mm_sqrt_pd(_mm_loadu_pd(x + k)));
    # endif

    for(;k<N;++k)
        x[k] = sqrt(x[k]);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void volumeOptimizer::calculateFarSides()
{
    farSides_.setSize(tets_.size());
    volume_.setSize(8*tets_.size());
    lengthSqr_.setSize(8*tets_.size());

    forAll(tets_, tetI)
    {
        const partTet& pt = tets_[tetI];
        farSide& side = farSides_[tetI];

        side.a = points_[pt.a()];
        side.b = points_[pt.b()];
        side.c = points_[pt.c()];
        side.normal = (side.b - side.a) ^ (side.c - side.a);
    }
}

template<int N>
void volumeOptimizer::measureTets
(
    const trial (&places)[N],
    scalar (&K)[N]
) const
{
    //- the arithmetic is that of tetrahedron::mag() and magSqr(), term by term
    double px[N], py[N], pz[N], Vmin[N], LSqMax[N];
    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
    {
        px[k] = places[k].position.x();
        py[k] = places[k].position.y();
        pz[k] = places[k].position.z();
        Vmin[k] = VGREAT;
        LSqMax[k] = 0.0;
    }

    forAll(farSides_, tetI)
    {
        const farSide side = farSides_[tetI];
        double V[N], L[N];

        # ifdef USE_OMP
        # pragma omp simd
        # endif
        for(int k=0;k<N;++k)
        {
            const double ax = px[k] - side.a.x();
            const double ay = py[k] - side.a.y();
            const double az = pz[k] - side.a.z();
            const double bx = px[k] - side.b.x();
            const double by = py[k] - side.b.y();
            const double bz = pz[k] - side.b.z();
            const double cx = px[k] - side.c.x();
            const double cy = py[k] - side.c.y();
            const double cz = pz[k] - side.c.z();

            V[k] =
                (1.0/6.0) *
                (
                    side.normal.x()*ax + side.normal.y()*ay + side.normal.z()*az
                );
            L[k] =
                (ax*ax + ay*ay + az*az) +
                (bx*bx + by*by + bz*bz) +
                (cx*cx + cy*cy + cz*cz);
        }

        # ifdef USE_OMP
        # pragma omp simd
        # endif
        for(int k=0;k<N;++k)
        {
            Vmin[k] = Vmin[k] < V[k] ? Vmin[k] : V[k];
            LSqMax[k] = LSqMax[k] > L[k] ? LSqMax[k] : L[k];
            volume_[N*tetI+k] = V[k];
            lengthSqr_[N*tetI+k] = L[k];
        }
    }

    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
        K[k] = Vmin[k] < SMALL * LSqMax[k] ? SMALL * LSqMax[k] : 0.0;
}

template<int N>
void volumeOptimizer::estimateFunc(trial (&places)[N]) const
{
    scalar K[N];
    measureTets(places, K);

    double func[N];
    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
        func[k] = 0.0;

    forAll(farSides_, tetI)
    {
        double V[N], L[N], stab[N], inverse[N];
        # ifdef USE_OMP
        # pragma omp simd
        # endif
        for(int k=0;k<N;++k)
        {
            V[k] = volume_[N*tetI+k];
            L[k] = lengthSqr_[N*tetI+k];
            stab[k] = V[k] * V[k] + K[k];
        }

        squareRoots(stab);

        # ifdef USE_OMP
        # pragma omp simd
        # endif
        for(int k=0;k<N;++k)
            stab[k] = 0.5 * (V[k] + stab[k]);

        estimateInverse23(stab, inverse);

        # ifdef USE_OMP
        # pragma omp simd
        # endif
        for(int k=0;k<N;++k)
            func[k] += L[k] * inverse[k];
    }

    # ifdef USE_OMP
    # pragma omp simd
    # endif
    for(int k=0;k<N;++k)
    {
        places[k].estimate = func[k];
        places[k].hasValue = false;
    }
}

volumeOptimizer::trial volumeOptimizer::tryPlace(const point& p) const
{
    trial places[1];
    places[0].position = p;
    estimateFunc(places);

    return places[0];
}

scalar volumeOptimizer::evaluateFunc(const trial& place) const
{
    if( place.hasValue )
        return place.value;

    const trial places[1] = {place};
    scalar K[1];
    measureTets(places, K);

    scalar func(0.0);

    forAll(farSides_, tetI)
    {
        const scalar Vtri = volume_[tetI];
        const scalar stab = sqrt(sqr(Vtri) + K[0]);
        const scalar Vstab = 0.5 * (Vtri + stab);

        func += lengthSqr_[tetI] / pow(Vstab, 2./3.);
    }

    place.value = func;
    place.hasValue = true;

    return func;
}

bool volumeOptimizer::isSmaller(const trial& first, const trial& second) const
{
    const scalar low(1.0 - estimateError), high(1.0 + estimateError);

    if
    (
        first.estimate < largestEstimate &&
        first.estimate * high < second.estimate * low
    )
        return true;

    if
    (
        second.estimate < largestEstimate &&
        second.estimate * high < first.estimate * low
    )
        return false;

    return evaluateFunc(first) < evaluateFunc(second);
}

bool volumeOptimizer::isConverged
(
    const trial& before,
    const trial& after,
    const trial& reference,
    const scalar tol
) const
{
    if( before.estimate < largestEstimate && after.estimate < largestEstimate )
    {
        const scalar change =
            mag(after.estimate - before.estimate) / reference.estimate;
        const scalar error = 10.0 * estimateError;

        if( change < tol - error )
            return true;
        if( change * (1.0 - error) > tol + error )
            return false;
    }

    return
        mag(evaluateFunc(after) - evaluateFunc(before))
      / evaluateFunc(reference) < tol;
}

void volumeOptimizer::evaluateGradientsExact
(
    vector& gradF,
    tensor& gradGradF
) const
{
    gradF = vector::zero;
    gradGradF = tensor::zero;
    label nDegenerateTets = 0;

    trial places[1];
    places[0].position = points_[pointI_];
    scalar K[1];
    measureTets(places, K);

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
        const scalar stab = sqrt(sqr(Vtri) + K[0]);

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
    // Suppressed per-call degenerate-tet spam. Re-enable locally if needed.
}

volumeOptimizer::trial volumeOptimizer::optimiseDivideAndConquer(const scalar tol)
{
    point& pOpt = points_[pointI_];

    pOpt = 0.5 * (bb_.max() + bb_.min());
    point currCentre = pOpt;
    scalar dx = (bb_.max().x() - bb_.min().x()) / 2.0;
    scalar dy = (bb_.max().y() - bb_.min().y()) / 2.0;
    scalar dz = (bb_.max().z() - bb_.min().z()) / 2.0;

    label iter(0);

    //- find the value of the functional in the centre of the bnd box
    trial before, after(tryPlace(pOpt));

    do
    {
        before = after;

        trial parts[8];
        for(label i=0;i<8;++i)
        {
            point& centre = parts[i].position;
            centre.x() = currCentre.x() + 0.5 * dirVecs[i].x() * dx;
            centre.y() = currCentre.y() + 0.5 * dirVecs[i].y() * dy;
            centre.z() = currCentre.z() + 0.5 * dirVecs[i].z() * dz;
        }

        estimateFunc(parts);

        after.position = vector::zero;
        after.estimate = after.value = VGREAT;
        after.hasValue = true;

        for(label i=0;i<8;++i)
            if( isSmaller(parts[i], after) )
                after = parts[i];

        //- set the centre with the minimum value
        //- as the centre for future search
        currCentre = after.position;
        pOpt = after.position;

        //- halve the search range
        dx *= 0.5;
        dy *= 0.5;
        dz *= 0.5;

        # ifdef DEBUGSmooth
        Info << "Point position " << pOpt << endl;
        Info << "Func before " << evaluateFunc(before) << endl;
        Info << "Func after " << evaluateFunc(after) << endl;
        # endif

        if( isConverged(before, after, after, tol) )
            break;
    } while( ++iter < 10 );

    return after;
}

volumeOptimizer::trial volumeOptimizer::optimiseSteepestDescent(const scalar tol)
{
    label iter(0);

    point& p = points_[pointI_];

    # ifdef DEBUGSmooth
    Info << nl << "Smoothing point " << pointI_
         << " with coordinates " << p << endl;
    scalar Vmina(VGREAT);
    forAll(tets_, tetI)
    Vmina = Foam::min(Vmina, tets_[tetI].mag(points_));
    Info << "Vmin before " << Vmina << endl;
    # endif

    vector gradF;
    vector disp(vector::zero);
    tensor gradGradF;
    point pOrig;

    trial before, after(tryPlace(p));

    bool finished;
    do
    {
        finished = false;
        pOrig = p;
        before = after;

        evaluateGradientsExact(gradF, gradGradF);

        const scalar determinant = Foam::det(gradGradF);
        if( determinant > SMALL )
        {
            disp = (inv(gradGradF, determinant) & gradF);

            p -= disp;

            after = tryPlace(p);

            # ifdef DEBUGSmooth
            Info << nl << "gradF " << gradF << endl;
            Info << "gradGradF " << gradGradF << endl;
            Info << "det(gradGradF) " << determinant << endl;
            Info << "disp " << disp << endl;
            Info << "Func before " << evaluateFunc(before) << endl;
            Info << "Func after " << evaluateFunc(after) << endl;
            # endif

            scalar relax(0.8);
            label nLoops(0);

            while( isSmaller(before, after) )
            {
                p = pOrig - relax * disp;
                relax *= 0.5;
                after = tryPlace(p);

                if( isSmaller(after, before) )
                    continue;

                if( ++nLoops == 5 )
                {
                    //- it seems that this direction is wrong, stop the loop
                    p = pOrig;
                    disp = vector::zero;
                    finished = true;
                    after = before;
                }
            }

            if( isConverged(before, after, before, tol) )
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
            after = tryPlace(p);
        }
    } while( (++iter < 10) && !finished );

    # ifdef DEBUGSmooth
    scalar Vmin(VGREAT);
    forAll(tets_, tetI)
        Vmin = Foam::min(Vmin, tets_[tetI].mag(points_));

    Info << nl << "New coordinates for point "
        << pointI_ << " are " << p << endl;
    Info << "Num iterations " << iter << " gradient " << gradF << endl;
    Info << "Vmin " << Vmin << endl;
    # endif

    return after;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
