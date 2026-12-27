/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::layerHeights

Description
    The heights of the layers on a wall, worked out from what was asked for:

        firstLayerThickness   height of the cell at the wall
        firstLayerAspectRatio the same, as the wall cell's width over height
        totalThickness        height of all layers together
        thicknessRatio        growth from one layer to the next
        nOuterLayers          how many layers, counted from outside, grow by
        outerThicknessRatio   this ratio instead, or "automatic" to fill the
                              cell row the layers are cut from
        keepFirstLayerThickness  where the layers do not fit, leave the outer
                              ones out instead of squeezing them all
        exactFirstLayerThickness  make room for the layers where the cells
                              above allow it. Elsewhere the growth is lowered,
                              then outer layers are left out; the first height
                              is kept
        maxLayerStep          by how many layers neighbouring wall cells may
                              differ
        layerExitAngle        no layers where two walls meet at a narrower
                              angle, in degrees

    With a first height and a total thickness the growth follows from the two.

\*---------------------------------------------------------------------------*/

#ifndef layerHeights_H
#define layerHeights_H

#include "dictionary.H"
#include "DynamicList.H"
#include "scalarField.H"
#include "ITstream.H"

namespace Foam
{

class layerHeights
{
    // Sum of n heights starting at one and growing by r
    static scalar series(const label n, const scalar r)
    {
        scalar sum(0), h(1);
        for(label i=0;i<n;++i, h*=r)
            sum += h;
        return sum;
    }

    // Heights with a given first height, growth and outer growth
    scalarList stack(const scalar h, const scalar r, const scalar rOut) const
    {
        scalarList heights(nLayers);
        scalar now(h);
        forAll(heights, i)
        {
            if( i > 0 )
                now *= (i >= Foam::max(nLayers - nOuter, 1) ? rOut : r);
            heights[i] = now;
        }
        return heights;
    }


public:

    label nLayers;
    scalar ratio;
    scalar first;
    scalar aspect;
    scalar total;
    label nOuter;
    scalar outerRatio;
    bool outerAutomatic;
    bool keepFirst;
    bool exactFirst;
    label largestStep;
    scalar exitAngle;

    // The largest growth chosen automatically
    static scalar steepest() { return 2.0; }

    layerHeights()
    :
        nLayers(1),
        ratio(1.0),
        first(0.0),
        aspect(0.0),
        total(0.0),
        nOuter(0),
        outerRatio(1.0),
        outerAutomatic(false),
        keepFirst(false),
        exactFirst(false),
        largestStep(0),
        exitAngle(0.0)
    {}

    // Is there anything here the plain count and growth do not say
    bool given() const
    {
        return
            first > 0 || aspect > 0 || total > 0 || nOuter > 0 || keepFirst
         || exactFirst || largestStep > 0 || exitAngle > 0;
    }

    // Do the outer layers grow until they fill the row they are cut from
    bool fillsRow() const
    {
        return nOuter > 0 && outerAutomatic && total <= 0;
    }

    // Read what is there and leave the rest as it was
    void read(const dictionary& dict)
    {
        dict.readIfPresent("nLayers", nLayers);
        dict.readIfPresent("thicknessRatio", ratio);
        dict.readIfPresent("firstLayerThickness", first);
        dict.readIfPresent("firstLayerAspectRatio", aspect);
        dict.readIfPresent("totalThickness", total);
        dict.readIfPresent("nOuterLayers", nOuter);
        dict.readIfPresent("keepFirstLayerThickness", keepFirst);
        dict.readIfPresent("exactFirstLayerThickness", exactFirst);
        dict.readIfPresent("maxLayerStep", largestStep);
        dict.readIfPresent("layerExitAngle", exitAngle);

        if( dict.found("outerThicknessRatio") )
        {
            const token t(dict.lookup("outerThicknessRatio"));
            if( t.isWord() && t.wordToken() == "automatic" )
            {
                outerAutomatic = true;
            }
            else if( t.isNumber() )
            {
                outerRatio = t.number();
                outerAutomatic = false;
            }
            else
            {
                FatalIOErrorInFunction(dict)
                    << "outerThicknessRatio is a number or \"automatic\""
                    << exit(FatalIOError);
            }
            if( nOuter == 0 )
                nOuter = Foam::max(nLayers/2, 1);
        }

        if
        (
            nLayers < 1 || ratio <= 0 || first < 0 || aspect < 0 || total < 0
         || outerRatio <= 0 || nOuter < 0
        )
        {
            FatalIOErrorInFunction(dict)
                << "Layer counts, heights and ratios must be positive"
                << exit(FatalIOError);
        }
    }

    // The heights wanted on a wall cell of the given width, in a row of the
    // given height
    scalarList wanted(const scalar width, const scalar row) const
    {
        scalar h = aspect > 0 ? width/aspect : first;
        scalar r = ratio;

        if( h > 0 && total > 0 && nOuter == 0 )
        {
            // First and total height are known, find the growth between them
            scalar low(1.0), high(10.0);
            for(label i=0;i<60;++i)
            {
                r = 0.5*(low + high);
                (h*series(nLayers, r) > total ? high : low) = r;
            }
        }
        else if( h <= 0 )
        {
            const scalar full = total > 0 ? total : row;
            const scalarList one(stack(1.0, r, outerRatio));
            h = full/sum(one);
        }

        scalar rOut = outerRatio;
        if( nOuter > 0 && outerAutomatic )
        {
            const scalar full = total > 0 ? total : row;
            scalar low(1.0), high(steepest());
            for(label i=0;i<60;++i)
            {
                rOut = 0.5*(low + high);
                (sum(stack(h, r, rOut)) > full ? high : low) = rOut;
            }
        }

        return stack(h, r, rOut);
    }

    // The same number of layers with the same first height, growing less so
    // that they fit the row. Where even equal heights do not fit, those
    static scalarList lowered(const scalarList& heights, const scalar row)
    {
        if( sum(heights) <= row )
            return heights;

        // Every growth to the same power keeps their proportions
        const scalar h = heights[0];
        scalarList result(heights);
        scalar low(0.0), high(1.0);
        for(label i=0;i<40;++i)
        {
            const scalar power = 0.5*(low + high);
            forAll(result, j)
                result[j] = h*Foam::pow(heights[j]/h, power);
            (sum(result) > row ? high : low) = power;
        }
        return result;
    }

    // Does the row have room for a cell of its own above the layers
    static bool roomAbove(const scalarList& heights, const scalar row)
    {
        return
            sum(heights) + 0.5*heights[heights.size() - 1]
         <= row*(1.0 + SMALL);
    }

    // How many cells the row can hold with the first ones at full height.
    // The last one takes what is left, at least half of its own height
    static label fitting(const scalarList& heights, const scalar row)
    {
        if( roomAbove(heights, row) )
            return heights.size() + 1;

        scalar below(0);
        label n(1);
        for(label i=1;i<heights.size();++i)
        {
            below += heights[i-1];
            if( below + 0.5*heights[i] > row*(1.0 + SMALL) )
                break;
            n = i + 1;
        }
        return n;
    }

    // Distances from the wall of the points that split the row into nCells
    static scalarList splits
    (
        const scalarList& heights,
        const label nCells,
        const scalar row
    )
    {
        scalarList at(Foam::max(nCells - 1, 0));
        scalar below(0);
        forAll(at, i)
        {
            below += heights[Foam::min(i, heights.size() - 1)];
            at[i] = below;
        }

        const scalar last =
            heights[Foam::min(at.size(), heights.size() - 1)];
        if( at.size() && below + 0.5*last > row*(1.0 + SMALL) )
        {
            const scalar squeeze = row/(below + last);
            forAll(at, i)
                at[i] *= squeeze;
        }
        return at;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
