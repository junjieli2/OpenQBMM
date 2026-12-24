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

Class
    Foam::populationBalanceSubModels::nucleationModels::secondaryNucleation

Description
    Nuclei of one size, formed by the crystals already in the cell, in
    proportion to a power of their area, taken as the second moment m_2 of the
    length,

    \f[
        J = k_b \sigma^b m_2^n,
    \f]

    and none at or below saturation, or where m_2 does not exceed m_{2,min}.

    \table
        Property     | Description                          | Required | Default
        kb           | Coefficient [m^(n - 3)/s]            | yes      |
        powCoeff     | Exponent b                           | yes      |
        areaExponent | Exponent n                           | no       | 1
        m2Min        | Area the crystals have to exceed [1/m] | no     | 0
        nucleationSize       | Size x_0 of a nucleus        | yes      |
        supersaturationField | Name of the field sigma      | no       | sigma
        m2Name       | Second moment | no | moment.2.populationBalance
    \endtable

SourceFiles
    secondaryNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef secondaryNucleation_H
#define secondaryNucleation_H

#include "nucleationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

/*---------------------------------------------------------------------------*\
                     Class secondaryNucleation Declaration
\*---------------------------------------------------------------------------*/

class secondaryNucleation
:
    public nucleationModel
{
    // Private data

        //- Exponent of the area
        const scalar areaExponent_;

        //- Coefficient
        const dimensionedScalar kb_;

        //- Exponent of the supersaturation
        const scalar powCoeff_;

        //- Second moment the crystals have to exceed
        const dimensionedScalar m2Min_;

        //- Size of a nucleus
        const dimensionedScalar nucleationSize_;

        //- Relative supersaturation
        const volScalarField& sigma_;

        //- Second moment of the length
        const volScalarField& m2_;


public:

    //- Runtime type information
    TypeName("secondaryNucleation");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        secondaryNucleation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~secondaryNucleation() = default;


    // Member Functions

        //- Rate of nucleation times the size of a nucleus to the given
        //  order, J x_0^k
        virtual scalar nucleationSource
        (
            const label& momentOrder,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace nucleationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
