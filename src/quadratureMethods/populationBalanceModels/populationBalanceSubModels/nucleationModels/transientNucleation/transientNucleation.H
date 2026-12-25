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
    Foam::populationBalanceSubModels::nucleationModels::transientNucleation

Description
    Nuclei of one size, formed at the rate of the classical theory of
    nucleation, which is reached some time after the solution becomes
    supersaturated, and slowed down by the area of the crystals in the cell,

    \f[
        J = A \exp\left[
                - \frac{B}{T^3 \ln^2(1 + \sigma)}
                - \alpha m_2
                - \frac{\tau}{t_\sigma}
            \right],
    \f]

    and none at or below saturation. The last factor is that of the
    non-stationary nucleation of Zeldovich, after Kashchiev (1969), with
    \f$\tau\f$ the time of induction and \f$t_\sigma\f$ the time for which the
    solution has been supersaturated. The size is a length.

    \f$t_\sigma\f$ is the field supersaturationTimeField, that of the cell at
    the end of the time step. Every model of a case has its own. It is set to zero where the solution is not
    supersaturated, is written with the others, and is read, if there, at the
    start of the run. It is not transported: in a flow it is the time of the
    place and not that of the solution that passes through it.

    \table
        Property             | Description                  | Required | Default
        A                    | Stationary rate without a barrier [1/(m^3 s)] \
                                                            | yes      |
        B                    | Coefficient of the barrier [K^3] | yes  |
        inductionTime        | Time of induction tau [s]    | no       | 0
        alpha                | Coefficient of the area [m]  | no       | 0
        nucleationSize       | Size x_0 of a nucleus        | yes      |
        supersaturationField | Name of the field sigma      | no       | sigma
        supersaturationTimeField | Name of the field t_sigma \
                                                | no | supersaturationTime
        TField               | Name of the temperature      | no       | T
        m2Name       | Second moment | no | moment.2.populationBalance
    \endtable

    Reference
    \verbatim
        "Solution of the non-steady state problem in nucleation kinetics"
        D Kashchiev
        Surface Science
        Volume 14, Pages 209-220, 1969
    \endverbatim

SourceFiles
    transientNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef transientNucleation_H
#define transientNucleation_H

#include "nucleationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{

/*---------------------------------------------------------------------------*\
                     Class transientNucleation Declaration
\*---------------------------------------------------------------------------*/

class transientNucleation
:
    public nucleationModel
{
    // Private data

        //- Rate of nucleation without a barrier
        const dimensionedScalar A_;

        //- Coefficient of the barrier
        const dimensionedScalar B_;

        //- Time of induction
        const dimensionedScalar inductionTime_;

        //- Coefficient of the area
        const dimensionedScalar alpha_;

        //- Size of a nucleus
        const dimensionedScalar nucleationSize_;

        //- Relative supersaturation
        const volScalarField& sigma_;

        //- Temperature
        const volScalarField& T_;

        //- Second moment of the length, where the area has a part
        const volScalarField* m2_;

        //- Time for which the solution has been supersaturated
        volScalarField supersaturationTime_;


    // Private Member Functions

        //- Nuclei formed per unit volume and time in a cell [1/(m^3 s)]
        scalar rate(const label celli) const;


public:

    //- Runtime type information
    TypeName("transientNucleation");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        transientNucleation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~transientNucleation() = default;


    // Member Functions

        //- Add the time step to the time of the supersaturated cells
        virtual void preUpdate();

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
