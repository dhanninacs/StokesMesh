/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::symmEigen

Description
    Eigenvalues, in ascending order, and unit eigenvectors of a symmetric
    3x3 tensor, by Jacobi rotations (Golub and Van Loan, Matrix Computations,
    section 8.5).

    OpenFOAM's eigenValues() solves the characteristic cubic and stops the
    program when rounding makes two nearly equal roots look complex, which
    ordinary surface normals produce. Rotations cannot fail that way, and the
    vectors stay orthogonal when values are equal.

\*---------------------------------------------------------------------------*/

#ifndef symmEigen_H
#define symmEigen_H

#include "symmTensor.H"
#include "vector.H"

namespace Foam
{

class symmEigen
{
    // Private data

        vector values_;

        //- vectors_[i] belongs to values_[i]
        vector vectors_[3];

public:

    explicit symmEigen(const symmTensor& t)
    {
        scalar a[3][3] =
        {
            {t.xx(), t.xy(), t.xz()},
            {t.xy(), t.yy(), t.yz()},
            {t.xz(), t.yz(), t.zz()}
        };
        scalar v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

        const scalar size =
            mag(a[0][0]) + mag(a[1][1]) + mag(a[2][2])
          + mag(a[0][1]) + mag(a[0][2]) + mag(a[1][2]);

        for(label sweep=0;sweep<16;++sweep)
        {
            const scalar off = mag(a[0][1]) + mag(a[0][2]) + mag(a[1][2]);
            if( !(off > 1e-17 * size) )
                break;

            for(label p=0;p<2;++p)
                for(label q=p+1;q<3;++q)
                {
                    if( mag(a[p][q]) <= 1e-19 * size )
                        continue;

                    const scalar theta = (a[q][q] - a[p][p]) / (2.0*a[p][q]);
                    const scalar s =
                        (theta < 0 ? -1.0 : 1.0)
                      / (mag(theta) + ::sqrt(theta*theta + 1.0));
                    const scalar cosine = 1.0 / ::sqrt(s*s + 1.0);
                    const scalar sine = s * cosine;

                    for(label k=0;k<3;++k)
                    {
                        const scalar x = a[k][p], y = a[k][q];
                        a[k][p] = cosine*x - sine*y;
                        a[k][q] = sine*x + cosine*y;
                    }
                    for(label k=0;k<3;++k)
                    {
                        const scalar x = a[p][k], y = a[q][k];
                        a[p][k] = cosine*x - sine*y;
                        a[q][k] = sine*x + cosine*y;
                    }
                    for(label k=0;k<3;++k)
                    {
                        const scalar x = v[k][p], y = v[k][q];
                        v[k][p] = cosine*x - sine*y;
                        v[k][q] = sine*x + cosine*y;
                    }
                }
        }

        label order[3] = {0, 1, 2};
        for(label i=0;i<2;++i)
            for(label j=i+1;j<3;++j)
                if( a[order[j]][order[j]] < a[order[i]][order[i]] )
                {
                    const label keep = order[i];
                    order[i] = order[j];
                    order[j] = keep;
                }

        for(label i=0;i<3;++i)
        {
            values_[i] = a[order[i]][order[i]];
            vectors_[i] = vector(v[0][order[i]], v[1][order[i]], v[2][order[i]]);
        }
    }

    //- The eigenvalues, smallest first
    const vector& values() const
    {
        return values_;
    }

    //- The unit eigenvector that belongs to values()[i]
    const vector& vectorOf(const label i) const
    {
        return vectors_[i];
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
