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
    Foam::populationBalanceSubModels::aggregationKernels::
    coalescenceEfficiencyKernels::IlievskiSizeDependent

Description
    The efficiency of Ilievski and Livk (2006), class Ilievski, applied to the
    sizes of the two crystals that collide, in place of the mean size of all
    of them, and reduced for large crystals,

    \f[
        P_c = \psi_0 \left[
            1 + C \mu^{3/2}
            \left( \frac{\dot{\gamma}^2}{U_\mathrm{tip}} \right)^p
            \left( \frac{L_{12}}{G(L_{12})} \right)^3
        \right]^{-1}
        \left[
            1 + \left( \frac{L}{L_c} \right)^q
        \right]^{-1},
        \qquad
        L_{12} = \frac{2 L_1 L_2}{L_1 + L_2},
    \f]

    with G the growth rate of the crystals at the size \f$L_{12}\f$
    (growingCrystals) and L the size of the larger of the two crystals or,
    with cutoffLength mean, \f$L_{12}\f$. The exponent p is 9/4 in the
    reference. C is written for quantities in SI units, and its value belongs
    to that of p. The crystals of a solution that does not grow them do not
    aggregate.

    \table
        Property      | Description                    | Required | Default
        psi0          | Efficiency of small crystals without shear | yes |
        CIlievski     | Coefficient C                  | yes      |
        Utip          | Speed of the tip [m/s]         | yes      |
        shearExponent | Exponent p                     | no       | 2.25
        cutoffSize    | Size L_c of half the efficiency [m] | yes |
        cutoffExponent | Exponent q                    | yes      |
        cutoffLength  | Size L, max or mean            | no       | max
    \endtable

    The dissipation rate, the viscosity and the density can be given as well
    (turbulentShear).

    Reference
    \verbatim
        "An agglomeration efficiency model for gibbsite precipitation in a
        turbulently stirred vessel"
        D Ilievski, I Livk
        Chemical Engineering Science
        Volume 61, Pages 2010-2022, 2006
    \endverbatim

SourceFiles
    IlievskiSizeDependentEfficiency.C

\*---------------------------------------------------------------------------*/

#ifndef IlievskiSizeDependentEfficiency_H
#define IlievskiSizeDependentEfficiency_H

#include "growingCrystals.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceEfficiencyKernels
{

/*---------------------------------------------------------------------------*\
                    Class IlievskiSizeDependent Declaration
\*---------------------------------------------------------------------------*/

class IlievskiSizeDependent
:
    public growingCrystals
{
    // Private data

        //- Efficiency of small crystals without shear
        const scalar psi0_;

        //- Coefficient of the shear
        const scalar CIlievski_;

        //- Speed of the tip of the impeller
        const dimensionedScalar Utip_;

        //- Exponent of the shear
        const scalar shearExponent_;

        //- Size of half the efficiency
        const dimensionedScalar cutoffSize_;

        //- Exponent of the size
        const scalar cutoffExponent_;

        //- Whether the size is that of the larger crystal, or the mean
        const bool cutoffMax_;


public:

    //- Runtime type information
    TypeName("IlievskiSizeDependent");


    // Constructors

        //- Construct from components
        IlievskiSizeDependent
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const word& continuousPhase
        );


    //- Destructor
    virtual ~IlievskiSizeDependent() = default;


    // Member Functions

        //- Efficiency of the collisions of two crystals [-]
        virtual scalar Pc
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace coalescenceEfficiencyKernels
} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
