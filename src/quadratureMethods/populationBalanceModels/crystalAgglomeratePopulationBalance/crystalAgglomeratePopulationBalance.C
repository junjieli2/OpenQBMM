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

\*---------------------------------------------------------------------------*/

#include "crystalAgglomeratePopulationBalance.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{
    defineTypeNameAndDebug(crystalAgglomeratePopulationBalance, 0);

    addToRunTimeSelectionTable
    (
        populationBalanceModel,
        crystalAgglomeratePopulationBalance,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dictionary
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::populationDict
(
    const dictionary& dict,
    const word& name,
    const word& pair
)
{
    dictionary population(dict.subDict(name));

    // What a population cannot do, or takes from the dictionary of the two
    if (population.getOrDefault<Switch>("aggregation", false))
    {
        FatalIOErrorInFunction(population)
            << "The entry aggregation of the population " << name
            << " is on: the aggregation is that of the dictionary "
            << "aggregation beside those of the populations." << nl
            << exit(FatalIOError);
    }

    if
    (
        name == "singleCrystal"
     && population.getOrDefault<Switch>("breakup", false)
    )
    {
        FatalIOErrorInFunction(population)
            << "The breakup of the single crystals is not described." << nl
            << exit(FatalIOError);
    }

    for
    (
        const word& entryName
      : wordList
        ({
            "aggregationKernel",
            "soluteExchange",
            "odeCoeffs"
        })
    )
    {
        if (population.found(entryName))
        {
            FatalIOErrorInFunction(population)
                << "The entry " << entryName << " is not one of the "
                << "population " << name << ": the aggregation kernels, the "
                << "exchange with the solute and the integration are given "
                << "beside the dictionaries of the populations." << nl
                << exit(FatalIOError);
        }
    }

    if
    (
        name == "agglomerate"
     && population.getOrDefault<Switch>("nucleation", false)
    )
    {
        FatalIOErrorInFunction(population)
            << "The nuclei that are agglomerates are those of the models of "
            << "the dictionary nucleation beside those of the populations, "
            << "with their agglomerateFraction." << nl
            << exit(FatalIOError);
    }

    population.add("odeCoeffs", dict.subDict("odeCoeffs"));

    if (!population.found("diffusionModel"))
    {
        dictionary diffusion;
        diffusion.add("diffusionModel", "none");
        population.add("diffusionModel", diffusion);
    }

    // The aggregation of two particles of the population that make another
    // of it
    if (!pair.empty())
    {
        const dictionary& aggregation = dict.subOrEmptyDict("aggregation");

        if (aggregation.found(pair))
        {
            population.set("aggregation", true);
            population.add("aggregationKernel", aggregation.subDict(pair));
        }
    }

    return population;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::shapeFactor
(
    const dictionary& dict,
    const word& name
)
{
    const dictionary& population = dict.subDict(name);

    const scalar factor =
        population.getOrDefault<scalar>
        (
            "shapeFactor",
            constant::mathematical::pi/6
        );

    if (factor <= 0)
    {
        FatalIOErrorInFunction(population)
            << "The shape factor of the population " << name << " is "
            << factor << ", and has to be positive." << nl
            << exit(FatalIOError);
    }

    return factor;
}


Foam::dictionary
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::soluteDict
(
    const dictionary& dict
)
{
    dictionary solute(dict.subOrEmptyDict("soluteExchange"));

    if (solute.found("shapeFactor"))
    {
        FatalIOErrorInFunction(solute)
            << "The shape factors are those of the dictionaries singleCrystal "
            << "and agglomerate." << nl
            << exit(FatalIOError);
    }

    solute.add("shapeFactor", shapeFactor(dict, "singleCrystal"));

    return solute;
}


Foam::autoPtr<Foam::populationBalanceSubModels::aggregationKernel>
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::kernel
(
    const word& pair
) const
{
    const dictionary& aggregation =
        populationBalanceProperties_.subDict(type() + "Coeffs")
       .subOrEmptyDict("aggregation");

    if (!aggregation.found(pair))
    {
        return nullptr;
    }

    return populationBalanceSubModels::aggregationKernel::New
    (
        aggregation.subDict(pair),
        phi_.mesh()
    );
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::readNucleation()
{
    const wordList names(nucleationDict_.toc());

    // The single-crystal model, if transient, owns its own clock too.
    label nTransient =
        singleDict_.getOrDefault<Switch>("nucleation", false)
     && singleDict_.subDict("nucleationModel").get<word>("nucleationModel")
        == "transientNucleation";

    for (const word& name : names)
    {
        if
        (
            nucleationDict_.subDict(name).get<word>("nucleationModel")
         == "transientNucleation"
        )
        {
            ++nTransient;
        }
    }

    nucleationModels_.resize(names.size());
    agglomerateFractions_.resize(names.size());

    forAll(names, i)
    {
        dictionary& dict = nucleationDict_.subDict(names[i]);

        // A stable name per model makes restarts independent of entry order.
        if
        (
            nTransient > 1
         && dict.get<word>("nucleationModel") == "transientNucleation"
         && !dict.found("supersaturationTimeField")
        )
        {
            dict.add
            (
                "supersaturationTimeField",
                IOobject::groupName("supersaturationTime", names[i])
            );
        }

        nucleationModels_.set
        (
            i,
            populationBalanceSubModels::nucleationModel::New
            (
                dict,
                phi_.mesh()
            )
        );

        agglomerateFractions_[i] =
            dict.getCheck<scalar>
            (
                "agglomerateFraction",
                scalarMinMax::zero_one()
            );
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::checkQuadrature
(
    crystalPopulation& population
) const
{
    scalarQuadratureApproximation& quadrature = population.quadrature();
    const volScalarNode& node0 = quadrature.nodes()[0];

    bool usable =
        quadrature.momentOrders()[0].size() == 1
     && node0.lengthBased()
     && !node0.useVolumeFraction();

    for (label k = 0; k < 4; k++)
    {
        usable = usable && quadrature.moments().found(labelList(1, k));
    }

    if (!usable)
    {
        FatalErrorInFunction
            << "The population " << population.name() << " needs a size that "
            << "is a length, weights that are number densities and the first "
            << "four moments of the size in the set." << nl
            << exit(FatalError);
    }
}


inline Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::totalMoment
(
    const label k,
    const label celli
) const
{
    const labelList order(1, k);

    return
        single_.moment(order)[celli]
      + (k == 3 ? volumeRatio_ : scalar(1))*agglomerate_.moment(order)[celli];
}


inline void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateTotalMoments
(
    const label celli
)
{
    forAll(totalMoments_, k)
    {
        totalMoments_[k][celli] = totalMoment(k, celli);
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateTotalMoments()
{
    forAll(totalMoments_[0], celli)
    {
        updateTotalMoments(celli);
    }

    forAll(totalMoments_, k)
    {
        totalMoments_[k].correctBoundaryConditions();
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updatePairs
(
    const label celli
)
{
    pairs_.clear();

    if (!singleSingleKernel_ && !singleAgglomerateKernel_)
    {
        return;
    }

    // The nodes that hold particles
    const auto particles = [celli]
    (
        const scalarQuadratureApproximation& quadrature,
        DynamicList<scalar>& n,
        DynamicList<scalar>& L
    )
    {
        forAll(quadrature.nodes(), nodei)
        {
            const volScalarNode& node = quadrature.nodes()[nodei];

            if
            (
                node.weight()[celli] > 0
             && node.abscissae()[0][celli] > 0
            )
            {
                n.append(node.weight()[celli]);
                L.append(node.abscissae()[0][celli]);
            }
        }
    };

    DynamicList<scalar> nSingle;
    DynamicList<scalar> LSingle;

    particles(single_.quadrature(), nSingle, LSingle);

    if (singleSingleKernel_)
    {
        const auto& K = singleSingleKernel_();

        // Every pair once: the two orders of a pair of different nodes, or
        // half the pairs of a node with itself
        forAll(nSingle, i)
        {
            for (label j = i; j < nSingle.size(); j++)
            {
                const scalar beta =
                    0.5
                   *(
                        K.Ka(LSingle[i], LSingle[j], Zero, celli)
                      + K.Ka(LSingle[j], LSingle[i], Zero, celli)
                    );

                pairs_.append
                (
                    nodePair
                    {
                        (i == j ? 0.5 : 1.0)*nSingle[i]*nSingle[j]*beta,
                        LSingle[i],
                        LSingle[j],
                        0,
                        (pow3(LSingle[i]) + pow3(LSingle[j]))/volumeRatio_
                    }
                );
            }
        }
    }

    if (singleAgglomerateKernel_)
    {
        DynamicList<scalar> nAgglomerate;
        DynamicList<scalar> LAgglomerate;

        particles(agglomerate_.quadrature(), nAgglomerate, LAgglomerate);

        const auto& K = singleAgglomerateKernel_();

        forAll(nSingle, i)
        {
            forAll(nAgglomerate, j)
            {
                pairs_.append
                (
                    nodePair
                    {
                        nSingle[i]*nAgglomerate[j]
                       *K.Ka(LSingle[i], LAgglomerate[j], Zero, celli),
                        LSingle[i],
                        0,
                        LAgglomerate[j],
                        pow3(LSingle[i])/volumeRatio_
                      + pow3(LAgglomerate[j])
                    }
                );
            }
        }
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateSolute
(
    const label celli
)
{
    updateTotalMoments(celli);

    if (soluteExchange_)
    {
        soluteExchange_->update(celli, totalMoments_[3][celli]);
    }
}


// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

bool
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::validSourceState
(
    const label celli
) const
{
    return
        !soluteExchange_
     || soluteExchange_->validTrial(celli, totalMoment(3, celli));
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateCellMomentSource
(
    const label celli
)
{
    updateSolute(celli);
    updatePairs(celli);
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::cellMomentSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{
    const label k = momentOrder[0];
    const bool single = &quadrature == &single_.quadrature();

    scalar source =
        (single ? single_ : agglomerate_).cellMomentSource
        (
            momentOrder,
            celli,
            quadrature,
            environment
        );

    forAll(nucleationModels_, i)
    {
        // The nuclei of both kinds have the same volume of solid
        source +=
            (
                single
              ? 1 - agglomerateFractions_[i]
              : agglomerateFractions_[i]*pow(volumeRatio_, -k/3.0)
            )
           *nucleationModels_[i].nucleationSource(k, celli, environment);
    }

    for (const nodePair& pair : pairs_)
    {
        const bool two = pair.agglomerate == 0;

        if (single)
        {
            source -=
                pair.rate
               *(
                    pow(pair.single1, k)
                  + (two ? pow(pair.single2, k) : scalar(0))
                );
        }
        else
        {
            source +=
                pair.rate
               *(
                    pow(pair.volume, k/3.0)
                  - (two ? scalar(0) : pow(pair.agglomerate, k))
                );
        }
    }

    return source;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::maxLocalDt
(
    const label celli
) const
{
    return min(single_.maxLocalDt(celli), agglomerate_.maxLocalDt(celli));
}


bool
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::removeNodes
(
    const label celli
)
{
    if (!single_.removesNodes() && !agglomerate_.removesNodes())
    {
        return false;
    }

    // The rates of growth at the present state of the cell
    updateSolute(celli);

    const bool removedSingle = single_.removeNodes(celli);
    const bool removedAgglomerate = agglomerate_.removeNodes(celli);

    return removedSingle || removedAgglomerate;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::crystalPopulation::crystalPopulation
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    univariatePopulationBalance
    (
        name, dict, phi, List<supportType>(1, supportType::RPlus), true
    )
{
    // The local step is that of the two populations
    doNotWriteLocalDt();
}


Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::crystalAgglomeratePopulationBalance
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    populationBalanceModel(name, dict, phi),
    odeType(phi.mesh(), dict),
    singleDict_(populationDict(dict, "singleCrystal", word::null)),
    agglomerateDict_
    (
        populationDict(dict, "agglomerate", "agglomerateAgglomerate")
    ),
    soluteDict_(soluteDict(dict)),
    volumeRatio_
    (
        shapeFactor(dict, "agglomerate")/shapeFactor(dict, "singleCrystal")
    ),
    soluteExchange_
    (
        dict.found("soluteExchange")
      ? new Foam::populationBalanceSubModels::soluteExchange
        (
            soluteDict_,
            phi.mesh()
        )
      : nullptr
    ),
    totalMoments_
    (
        [&]
        {
            // The laws of the populations look these up
            PtrList<volScalarField> moments(4);

            forAll(moments, k)
            {
                moments.set
                (
                    k,
                    new volScalarField
                    (
                        IOobject
                        (
                            IOobject::groupName
                            (
                                "moment." + Foam::name(k),
                                name
                            ),
                            phi.mesh().time().timeName(),
                            phi.mesh(),
                            IOobject::NO_READ,
                            IOobject::AUTO_WRITE
                        ),
                        phi.mesh(),
                        dimensionedScalar(pow(dimLength, k - 3), Zero),
                        zeroGradientFvPatchScalarField::typeName
                    )
                );
            }

            return moments;
        }()
    ),
    single_("singleCrystal", singleDict_, phi),
    agglomerate_("agglomerate", agglomerateDict_, phi),
    singleSingleKernel_(kernel("singleSingle")),
    singleAgglomerateKernel_(kernel("singleAgglomerate")),
    nucleationDict_(dict.subOrEmptyDict("nucleation")),
    nucleationModels_(),
    agglomerateFractions_(),
    pairs_()
{
    readNucleation();

    for (const entry& e : dict.subOrEmptyDict("aggregation"))
    {
        if
        (
            !wordList
            ({
                "singleSingle",
                "singleAgglomerate",
                "agglomerateAgglomerate"
            }).found(e.keyword())
        )
        {
            FatalIOErrorInFunction(dict.subDict("aggregation"))
                << "Unknown pair " << e.keyword() << nl
                << "    Valid ones are singleSingle, singleAgglomerate and "
                << "agglomerateAgglomerate." << nl
                << exit(FatalIOError);
        }
    }

    checkQuadrature(single_);
    checkQuadrature(agglomerate_);

    if (singleSingleKernel_ && single_.growth())
    {
        singleSingleKernel_->setGrowthRate
        (
            [this](const scalar d, const label celli)
            {
                return single_.growthRate(d, celli);
            }
        );
    }

    if
    (
        singleAgglomerateKernel_
     && (single_.growth() || agglomerate_.growth())
    )
    {
        singleAgglomerateKernel_->setGrowthRate
        (
            [this](const scalar d, const label celli)
            {
                return
                    0.5
                   *(
                        single_.growthRate(d, celli)
                      + agglomerate_.growthRate(d, celli)
                    );
            }
        );
    }

    updateTotalMoments();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::realizableCo() const
{
    return min(single_.realizableCo(), agglomerate_.realizableCo());
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::CoNum() const
{
    return 0;
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::solve()
{
    // The kernels read the flow as it is at the start of the step
    single_.preUpdateKernels();
    agglomerate_.preUpdateKernels();

    if (singleSingleKernel_)
    {
        singleSingleKernel_->preUpdate();
    }

    if (singleAgglomerateKernel_)
    {
        singleAgglomerateKernel_->preUpdate();
    }

    single_.transport();
    agglomerate_.transport();

    // The solute starts from the moments as transported, before they are
    // inverted
    updateTotalMoments();

    if (soluteExchange_)
    {
        soluteExchange_->start(totalMoments_[3]);
    }

    // With the supersaturation the sources start from
    single_.startMomentSources();

    for (auto& model : nucleationModels_)
    {
        model.preUpdate();
    }

    single_.quadrature().updateQuadrature(true);
    agglomerate_.quadrature().updateQuadrature(true);

    UPtrList<scalarQuadratureApproximation> quadratures(2);
    quadratures.set(0, &single_.quadrature());
    quadratures.set(1, &agglomerate_.quadrature());

    odeType::solve(quadratures, 0);

    updateTotalMoments();

    if (soluteExchange_)
    {
        soluteExchange_->finish(totalMoments_[3]);
    }
}


bool
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::readIfModified()
{
    odeType::read
    (
        populationBalanceProperties_.subDict(type() + "Coeffs")
    );

    return true;
}


// ************************************************************************* //
