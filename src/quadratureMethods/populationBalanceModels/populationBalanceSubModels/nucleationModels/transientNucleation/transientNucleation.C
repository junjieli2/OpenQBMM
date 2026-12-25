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

#include "transientNucleation.H"
#include "addToRunTimeSelectionTable.H"
#include "sizeMoment.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{
    defineTypeNameAndDebug(transientNucleation, 0);

    addToRunTimeSelectionTable
    (
        nucleationModel,
        transientNucleation,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{

// Name of the field of the history, which has to be of this model alone
static word historyName(const dictionary& dict, const fvMesh& mesh)
{
    const word name
    (
        dict.getOrDefault<word>
        (
            "supersaturationTimeField",
            "supersaturationTime"
        )
    );

    if
    (
        mesh.foundObject<regIOobject>(name)
     || mesh.foundObject<regIOobject>(name + "_0")
    )
    {
        FatalIOErrorInFunction(dict)
            << "The history field " << name << " or its old time is already "
            << "registered. Specify a distinct supersaturationTimeField for "
            << "each transientNucleation model." << nl
            << exit(FatalIOError);
    }

    return name;
}

}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::transientNucleation
::rate(const label celli) const
{
    const scalar sigma = sigma_[celli];
    const scalar time = supersaturationTime_[celli];

    if (sigma <= 0 || (inductionTime_.value() > 0 && time <= 0))
    {
        return 0;
    }

    scalar exponent = -B_.value()/(pow3(T_[celli])*sqr(log1p(sigma)));

    if (m2_)
    {
        exponent -= alpha_.value()*max((*m2_)[celli], scalar(0));
    }

    if (inductionTime_.value() > 0)
    {
        exponent -= inductionTime_.value()/time;
    }

    return A_.value()*exp(exponent);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::nucleationModels::transientNucleation
::transientNucleation
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    nucleationModel(dict, mesh),
    A_("A", inv(dimVolume*dimTime), dict),
    B_("B", pow3(dimTemperature), dict),
    inductionTime_
    (
        dimensionedScalar::getOrDefault("inductionTime", dict, dimTime, 0)
    ),
    alpha_(dimensionedScalar::getOrDefault("alpha", dict, dimLength, 0)),
    nucleationSize_("nucleationSize", dimLength, dict),
    sigma_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("supersaturationField", "sigma")
        )
    ),
    T_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("TField", "T")
        )
    ),
    m2_(alpha_.value() > 0 ? &sizeMoment(dict, mesh, 2) : nullptr),
    supersaturationTime_
    (
        IOobject
        (
            historyName(dict, mesh),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimTime, Zero),
        zeroGradientFvPatchScalarField::typeName
    )
{
    if
    (
        A_.value() < 0
     || B_.value() < 0
     || inductionTime_.value() < 0
     || alpha_.value() < 0
     || nucleationSize_.value() <= 0
    )
    {
        FatalIOErrorInFunction(dict)
            << "A, B, inductionTime and alpha cannot be negative, and the "
            << "crystals that form have to have a size." << nl
            << exit(FatalIOError);
    }

    // The value every solution of a time step starts from
    supersaturationTime_.oldTime();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void
Foam::populationBalanceSubModels::nucleationModels::transientNucleation
::preUpdate()
{
    const volScalarField& oldTime = supersaturationTime_.oldTime();
    const scalar deltaT = mesh_.time().deltaTValue();

    forAll(supersaturationTime_, celli)
    {
        supersaturationTime_[celli] =
            sigma_[celli] > 0 ? oldTime[celli] + deltaT : 0;
    }

    supersaturationTime_.correctBoundaryConditions();
}


Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::transientNucleation
::nucleationSource
(
    const label& momentOrder,
    const label celli,
    const label environment
) const
{
    return rate(celli)*pow(nucleationSize_.value(), momentOrder);
}


// ************************************************************************* //
