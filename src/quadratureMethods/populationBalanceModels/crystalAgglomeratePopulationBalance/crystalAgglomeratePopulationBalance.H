/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
    Copyright (C) 2026 Alberto Passalacqua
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
    Foam::PDFTransportModels::populationBalanceModels::
    crystalAgglomeratePopulationBalance

Description
    Population balances of single crystals and of the agglomerates they form,
    in one solution.

    Each population is a distribution of the length L of its particles, with
    its own laws of growth, and has the transport and the integration of the
    univariate population balance (univariatePopulationBalance). The nuclei
    are single crystals, or agglomerates in part. Two single crystals that
    collide and stick make an agglomerate, and an agglomerate that a single
    crystal or another agglomerate sticks to stays one. The agglomerates can
    break into smaller ones. With \f$s_k\f$ and \f$a_k\f$ the moments of
    order k of the length of the single crystals and of the agglomerates, the
    sources of the pairs of nodes i, j, of number densities \f$n_i\f$ and
    \f$n_j\f$, are

    \f[
        \frac{d s_k}{d t} =
          - \sum_{i, j \in s} n_i n_j \beta_{ss} L_i^k
          - \sum_{i \in s} \sum_{j \in a} n_i n_j \beta_{sa} L_i^k,
    \f]

    \f[
        \frac{d a_k}{d t} =
            \frac{1}{2} \sum_{i, j \in s} n_i n_j \beta_{ss} L_{ij}^k
          + \sum_{i \in s} \sum_{j \in a} n_i n_j \beta_{sa}
            \left( L_{ij}^k - L_j^k \right)
          + \frac{1}{2} \sum_{i, j \in a} n_i n_j \beta_{aa}
            \left( L_{ij}^k - L_i^k - L_j^k \right),
    \f]

    each \f$\beta\f$ an aggregation kernel of its own, symmetric in the two
    sizes; that of a mixed pair is given the size of the single crystal
    first. The particle a pair
    makes has the volume of the solid of the two,

    \f[
        k_a L_{ij}^3 = k_i L_i^3 + k_j L_j^3,
    \f]

    \f$k_s\f$ and \f$k_a\f$ being the volumes of the solid in a crystal and in
    an agglomerate of unit length. The collisions so conserve
    \f$k_s s_3 + k_a a_3\f$, and the solute, which is what the two
    populations do not hold (soluteExchange), is

    \f[
        C = M - \rho_c \left( k_s s_3 + k_a a_3 \right).
    \f]

    A nucleationModel of the single crystals makes single crystals. The
    dictionary nucleation, beside those of the populations, holds any number
    of others under names of choice, each with the fraction f of its nuclei
    that are agglomerates from the start. With J the rate of the model and
    \f$x_0\f$ the size of its nuclei as single crystals, the sources are

    \f[
        \frac{d s_k}{d t} = (1 - f) J x_0^k,
        \qquad
        \frac{d a_k}{d t} =
            f J \left[ \left( \frac{k_s}{k_a} \right)^{1/3} x_0 \right]^k,
    \f]

    the nuclei of both kinds having the same volume of solid.

    The breakup of the agglomerates is that of the univariate population
    balance: the fragments are agglomerates of the sizes the daughter
    distribution gives. That of an agglomerate into the single crystals it is
    made of, whose sizes it does not remember, is not described, and neither
    is that of the single crystals.

    The sources of the two populations are integrated together, so that both
    see the solute and the particles of the same instant.

    The fields moment.0 to moment.3 of the name of the population balance are
    the moments of the two populations together, for the laws that depend on
    all the crystals: those that take the name of a moment have these by
    default. The third is \f$s_3 + a_3 k_a/k_s\f$, that of single crystals of
    the same volume of solid. The kernels that depend on the rate of growth
    take that of the single crystals for a pair of them, that of the
    agglomerates for a pair of agglomerates, and the mean of the two for a
    mixed pair.

    The quadratures are quadratureProperties.singleCrystal and
    quadratureProperties.agglomerate, and the moments moment.k.singleCrystal
    and moment.k.agglomerate. The sizes are lengths and the weights number
    densities, with the first four moments in each set.

    A cell can hold fewer particles of a population than its inversion takes
    into account (smallM0). They then neither grow, nor dissolve, nor collide,
    and their moments are kept across time steps and restarts until there
    are enough.

    With several transientNucleation models, each named model keeps its
    history in supersaturationTime.<model name> unless supersaturationTimeField
    is specified. A lone model retains the name supersaturationTime.

    Impurities are not described.

    The two populations and their collisions are those of the reference, which
    describes the single crystals by a length and a width, and the
    agglomerates by their volume, without nucleation and with one kernel for
    all the pairs.

    Reference
    \verbatim
        "Agglomeration of needle-like crystals in suspension. II. Modeling"
        D R Ochsenbein, T Vetter, M Morari, M Mazzotti
        Crystal Growth & Design
        Volume 15, Pages 4296-4310, 2015
    \endverbatim

Usage
    \verbatim
    populationBalanceModel crystalAgglomerate;

    crystalAgglomerateCoeffs
    {
        soluteExchange
        {
            rhoCrystal      2662;
            saturationModel { solutionSaturationModel K2SO4H2O; ... }
        }

        singleCrystal
        {
            shapeFactor     0.6;
            growth          on;
            growthModel     { ... }
            nucleation      on;
            nucleationModel { ... }
        }

        agglomerate
        {
            shapeFactor     0.4;
            growth          on;
            growthModel     { ... }
            breakup         on;
            breakupKernel   { ... }
        }

        nucleation
        {
            primary
            {
                nucleationModel         transientNucleation;
                ...
                agglomerateFraction     0.4;
            }

            secondary
            {
                nucleationModel         secondaryNucleation;
                ...
                agglomerateFraction     0.1;
            }
        }

        aggregation
        {
            singleSingle            { aggregationKernel ... }
            singleAgglomerate       { aggregationKernel ... }
            agglomerateAgglomerate  { aggregationKernel ... }
        }

        odeCoeffs { ... }
    }
    \endverbatim

    The dictionaries of the populations are those of the univariate
    population balance, with diffusionModel none by default. Where the
    crystals can dissolve completely, both need minD.

    \table
        Property       | Description                       | Required | Default
        soluteExchange | Exchange with the solute          | no       |
        singleCrystal  | Laws of the single crystals       | yes      |
        agglomerate    | Laws of the agglomerates          | yes      |
        shapeFactor    | Volume of the solid of a particle of unit length, \
                         in each of the two                | no       | pi/6
        nucleation     | Nucleation models that make both, each with its \
                         agglomerateFraction               | no       |
        aggregation    | Kernels of the three pairs; one that is not given \
                         does not aggregate                | no       |
        odeCoeffs      | Integration of the sources        | yes      |
    \endtable

SourceFiles
    crystalAgglomeratePopulationBalance.C

\*---------------------------------------------------------------------------*/

#ifndef crystalAgglomeratePopulationBalance_H
#define crystalAgglomeratePopulationBalance_H

#include "univariatePopulationBalance.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

/*---------------------------------------------------------------------------*\
            Class crystalAgglomeratePopulationBalance Declaration
\*---------------------------------------------------------------------------*/

class crystalAgglomeratePopulationBalance
:
    public populationBalanceModel,
    protected realizableOdeSolver<volScalarMoment, volScalarNode>
{
    typedef realizableOdeSolver<volScalarMoment, volScalarNode> odeType;

    // Private classes

        //- One of the two populations: a univariate population balance whose
        //  sources are integrated with those of the other
        class crystalPopulation
        :
            public univariatePopulationBalance
        {
        public:

            //- Construct from the name of the population, its laws and the
            //  flux
            crystalPopulation
            (
                const word& name,
                const dictionary& dict,
                const surfaceScalarField& phi
            );

            using univariatePopulationBalance::cellMomentSource;
            using univariatePopulationBalance::growthRate;
            using univariatePopulationBalance::maxLocalDt;
            using univariatePopulationBalance::moment;
            using univariatePopulationBalance::preUpdateKernels;
            using univariatePopulationBalance::removeNodes;
            using univariatePopulationBalance::startMomentSources;

            //- The quadrature of the population
            scalarQuadratureApproximation& quadrature()
            {
                return quadrature_;
            }

            //- Whether the particles grow
            bool growth() const
            {
                return growth_;
            }

            //- Whether the nodes that dissolve are removed
            bool removesNodes() const
            {
                return minD_ > 0;
            }

            //- Nothing: the coefficients of the integration are read by the
            //  population balance of the two populations
            virtual bool readIfModified()
            {
                return true;
            }
        };


    // Private data

        //- Laws of the single crystals
        const dictionary singleDict_;

        //- Laws of the agglomerates, the aggregation of a pair of them
        //  included
        const dictionary agglomerateDict_;

        //- Exchange with the solute, with the shape factor of the single
        //  crystals
        const dictionary soluteDict_;

        //- Volume of an agglomerate over that of a single crystal of the
        //  same length
        const scalar volumeRatio_;

        //- Exchange with the solute, where the dictionary gives one
        autoPtr
        <
            Foam::populationBalanceSubModels::soluteExchange
        > soluteExchange_;

        //- Moments of order 0 to 3 of the two populations together
        PtrList<volScalarField> totalMoments_;

        //- Single crystals
        crystalPopulation single_;

        //- Agglomerates
        crystalPopulation agglomerate_;

        //- Aggregation kernel of two single crystals
        autoPtr
        <
            Foam::populationBalanceSubModels::aggregationKernel
        > singleSingleKernel_;

        //- Aggregation kernel of a single crystal and an agglomerate
        autoPtr
        <
            Foam::populationBalanceSubModels::aggregationKernel
        > singleAgglomerateKernel_;

        //- The dictionaries retained by the nucleation models
        dictionary nucleationDict_;

        //- Nucleation models whose nuclei are of both populations
        PtrList
        <
            Foam::populationBalanceSubModels::nucleationModel
        > nucleationModels_;

        //- Fraction of the nuclei of each that are agglomerates
        scalarList agglomerateFractions_;

        //- Pairs of nodes that make or enlarge an agglomerate, in the cell
        //  and at the stage the sources are evaluated at
        struct nodePair
        {
            //- Number of collisions that stick per unit volume and time
            scalar rate;

            //- Lengths of the single crystals that leave their population;
            //  the second is zero where one does
            scalar single1;
            scalar single2;

            //- Length of the agglomerate that takes the crystal, or zero
            scalar agglomerate;

            //- Cube of the length of the agglomerate made
            scalar volume;
        };

        DynamicList<nodePair> pairs_;


    // Private Member Functions

        //- The dictionary of a population, with the entries it takes from
        //  that of the two
        static dictionary populationDict
        (
            const dictionary& dict,
            const word& name,
            const word& pair
        );

        //- The volume of a particle of unit length of a population
        static scalar shapeFactor(const dictionary& dict, const word& name);

        //- The dictionary of the exchange with the solute
        static dictionary soluteDict(const dictionary& dict);

        //- The kernel of a pair, or null where it is not given
        autoPtr<Foam::populationBalanceSubModels::aggregationKernel> kernel
        (
            const word& pair
        ) const;

        //- Construct the nucleation models whose nuclei are of both
        //  populations
        void readNucleation();

        //- Stop the run if the moments of a population cannot be used
        void checkQuadrature(crystalPopulation& population) const;

        //- Moment of both populations, on the single-crystal volume basis
        inline scalar totalMoment(const label k, const label celli) const;

        //- Set the total moments of a cell
        inline void updateTotalMoments(const label celli);

        //- Set the total moments everywhere
        void updateTotalMoments();

        //- Set the total moments and the solute of a cell to those of its
        //  moments
        void updateSolute(const label celli);

        //- Set the pairs of nodes that aggregate in a cell
        void updatePairs(const label celli);


protected:

    // Protected Member Functions

        //- Set the solute, the total moments and the pairs of a cell to
        //  those of its moments and nodes
        virtual void updateCellMomentSource(const label celli);

        //- Whether the trial concentration admits the saturation model
        virtual bool validSourceState(const label celli) const override;

        //- Source of a moment of one of the two populations
        virtual scalar cellMomentSource
        (
            const labelList& momentOrder,
            const label celli,
            const scalarQuadratureApproximation& quadrature,
            const label environment
        );

        //- The shorter of the local steps the two populations allow
        virtual scalar maxLocalDt(const label celli) const;

        //- Remove the nodes that dissolve in the two populations
        virtual bool removeNodes(const label celli);


public:

    //- Runtime type information
    TypeName("crystalAgglomerate");


    // Constructors

        //- Construct from components
        crystalAgglomeratePopulationBalance
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );


    //- Destructor
    virtual ~crystalAgglomeratePopulationBalance() = default;


    // Member Functions

        //- Return the maximum Courant number ensuring moment realizability
        virtual scalar realizableCo() const;

        //- Return the courant number based on abscissae
        virtual scalar CoNum() const;

        //- Solve the two population balances
        virtual void solve();

        //- Read
        virtual bool readIfModified();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace populationBalanceModels
} // End namespace PDFTransportModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
