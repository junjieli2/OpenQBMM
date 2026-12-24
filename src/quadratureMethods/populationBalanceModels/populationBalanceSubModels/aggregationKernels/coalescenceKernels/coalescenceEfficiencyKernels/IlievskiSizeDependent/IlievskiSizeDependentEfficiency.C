/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

#include "IlievskiSizeDependentEfficiency.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceEfficiencyKernels
{
    defineTypeNameAndDebug(IlievskiSizeDependent, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        IlievskiSizeDependent,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::IlievskiSizeDependent::IlievskiSizeDependent
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    growingCrystals(dict, mesh, continuousPhase),
    psi0_(dict.get<scalar>("psi0")),
    CIlievski_(dict.get<scalar>("CIlievski")),
    Utip_("Utip", dimVelocity, dict),
    shearExponent_(dict.getOrDefault<scalar>("shearExponent", 2.25)),
    cutoffSize_("cutoffSize", dimLength, dict),
    cutoffExponent_(dict.get<scalar>("cutoffExponent")),
    cutoffMax_(dict.getOrDefault<word>("cutoffLength", "max") == "max")
{
    if (psi0_ < 0 || psi0_ > 1 || CIlievski_ < 0 || Utip_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "psi0 has to be between zero and one, CIlievski not negative "
            << "and Utip positive." << nl
            << exit(FatalIOError);
    }

    if
    (
        shearExponent_ <= 0
     || cutoffSize_.value() <= 0
     || cutoffExponent_ <= 0
    )
    {
        FatalIOErrorInFunction(dict)
            << "shearExponent, cutoffSize and cutoffExponent have to be "
            << "positive." << nl
            << exit(FatalIOError);
    }

    if (!cutoffMax_ && dict.get<word>("cutoffLength") != "mean")
    {
        FatalIOErrorInFunction(dict)
            << "cutoffLength is max or mean, and not "
            << dict.get<word>("cutoffLength") << '.' << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::IlievskiSizeDependent::Pc
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    if (d1 <= 0 || d2 <= 0)
    {
        return 0;
    }

    const scalar L = 2*d1*d2/(d1 + d2);
    const scalar G = growthRate_(L, celli);

    if (G <= 0)
    {
        return 0;
    }

    // Written so that it stays finite as the growth rate vanishes
    const scalar growth = pow3(G/L);
    const scalar shear =
        CIlievski_*pow(shear_.mu(celli), 1.5)
       *pow(sqr(shear_.rate(celli))/Utip_.value(), shearExponent_);

    const scalar size = cutoffMax_ ? max(d1, d2) : L;

    return
        (shear > 0 ? psi0_*growth/(growth + shear) : psi0_)
       /(1 + pow(size/cutoffSize_.value(), cutoffExponent_));
}


// ************************************************************************* //
