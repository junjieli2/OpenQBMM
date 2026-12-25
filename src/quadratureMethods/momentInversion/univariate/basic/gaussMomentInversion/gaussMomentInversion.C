/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "gaussMomentInversion.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(gaussMomentInversion, 0);

    addToRunTimeSelectionTable
    (
        univariateMomentInversion,
        gaussMomentInversion,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::gaussMomentInversion::gaussMomentInversion
(
    const dictionary& dict,
    const label nMaxNodes
)
:
    univariateMomentInversion(dict, nMaxNodes)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::gaussMomentInversion::correctRecurrence
(
    univariateMomentSet& moments,
    scalarList& alpha,
    scalarList& beta
)
{
    return; // No correction needed for Gauss quadrature
}

void Foam::gaussMomentInversion::calcNQuadratureNodes
(
    univariateMomentSet& moments
)
{
    label nRealizableMoments = moments.nRealizableMoments();

    if (nRealizableMoments >= 2)
    {
        if (nRealizableMoments % 2 != 0)
        {
            nInvertibleMoments_ = nRealizableMoments - 1;
        }
        else
        {
            nInvertibleMoments_ = nRealizableMoments;
        }
    }
    else
    {
        FatalErrorInFunction
            << "The moment set has one or less realizable moments." << nl
            << "    Moment set: " << moments
            << abort(FatalError);
    }

    // On R+, a step of growth from a single size can leave a variance
    // of round-off and a larger truncation error in the third moment.
    // Fitting the first four moments then divides that error by the
    // variance. The resulting distant node can grossly overpredict the
    // fourth and higher moments when the field is rebuilt from the nodes.
    //
    // Only reconsider a two-node rule where the fourth moment itself
    // failed the realizability test. A small variance alone says nothing
    // about the contribution of a genuine tail to the higher moments.
    if
    (
        moments.support() == supportType::RPlus
     && nRealizableMoments == 4
     && moments.nMoments() > 4
    )
    {
        const scalar mean = moments.alphaRecurrence()[0];
        const scalar variance = moments.betaRecurrence()[1];
        const scalar mean2 = sqr(mean);
        const scalar mono3 = moments.moment(1)*mean2;

        if
        (
            variance <= ROOTSMALL*mean2
         && mag(moments.moment(3) - mono3) <= ROOTSMALL*mono3
        )
        {
            // The two-node fourth moment per particle, (J^4)_{00}
            // of its Jacobi matrix J, is the minimum allowed by m0..m3.
            // Use the mean only if it fits the supplied m4 more closely.
            const scalar m4 = moments.moment(4)/moments.moment(0);
            const scalar minM4 =
                sqr(mean2 + variance)
              + variance*sqr(mean + moments.alphaRecurrence()[1]);

            if (minM4 - m4 > mag(m4 - sqr(mean2)))
            {
                nInvertibleMoments_ = 2;
            }
        }
    }

    nNodes_ = nInvertibleMoments_/2;

    abscissae_.setSize(nNodes_);
    weights_.setSize(nNodes_);
}

// ************************************************************************* //
