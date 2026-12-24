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

#include "secondaryNucleation.H"
#include "addToRunTimeSelectionTable.H"
#include "sizeMoment.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{
    defineTypeNameAndDebug(secondaryNucleation, 0);

    addToRunTimeSelectionTable
    (
        nucleationModel,
        secondaryNucleation,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::nucleationModels::secondaryNucleation
::secondaryNucleation
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    nucleationModel(dict, mesh),
    areaExponent_(dict.getOrDefault<scalar>("areaExponent", 1)),
    kb_("kb", pow(dimLength, areaExponent_ - 3)/dimTime, dict),
    powCoeff_(dict.get<scalar>("powCoeff")),
    m2Min_(dimensionedScalar::getOrDefault("m2Min", dict, inv(dimLength), 0)),
    nucleationSize_("nucleationSize", dimLength, dict),
    sigma_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("supersaturationField", "sigma")
        )
    ),
    m2_(sizeMoment(dict, mesh, 2))
{
    if
    (
        kb_.value() < 0
     || areaExponent_ < 0
     || m2Min_.value() < 0
     || nucleationSize_.value() <= 0
    )
    {
        FatalIOErrorInFunction(dict)
            << "kb, areaExponent and m2Min cannot be negative, and the "
            << "crystals that form have to have a size." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::secondaryNucleation
::nucleationSource
(
    const label& momentOrder,
    const label celli,
    const label environment
) const
{
    const scalar sigma = sigma_[celli];
    const scalar m2 = m2_[celli];

    if (sigma <= 0 || m2 <= m2Min_.value())
    {
        return 0;
    }

    return
        kb_.value()*pow(sigma, powCoeff_)*pow(m2, areaExponent_)
       *pow(nucleationSize_.value(), momentOrder);
}


// ************************************************************************* //
