[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4007235.svg)](https://doi.org/10.5281/zenodo.4007235)

```
/*---------------------------------------------------------------------------*\
               ____                    ____  ____  __  __ __  __
              / __ \                  / __ \|  _ \|  \/  |  \/  |
             | |  | |_ __   ___ _ __ | |  | | |_) | \  / | \  / |
             | |  | | '_ \ / _ \ '_ \| |  | |  _ <| |\/| | |\/| |
             | |__| | |_) |  __/ | | | |__| | |_) | |  | | |  | |
              \____/| .__/ \___|_| |_|\___\_\____/|_|  |_|_|  |_|
                    | |
                    |_|

  OpenQBMM - An open-source implementation of Quadrature-Based Moment Methods.

  Copyright (C) 2014-2025 OpenQBMM developers.

\*---------------------------------------------------------------------------*/
```

# OpenQBMM

OpenQBMM is a suite of solvers for the simulation of polydisperse
multiphase flows. For additional details, please visit our website at
[www.openqbmm.org](http://www.openqbmm.org).

> **Branch `develop/crystallization` of the fork
> [junjieli2/OpenQBMM](https://github.com/junjieli2/OpenQBMM)**
>
> This is a development branch of the OpenQBMM fork maintained by Junjie Li.
> It carries the crystallization models implemented by the author and the
> simulation framework behind the AIChE Journal paper cited below. The
> branch tracks the openfoam.com (ESI) line of OpenFOAM and is built and
> tested against OpenFOAM 2412.

## Associated publication

The crystallization implementation in this branch is described in:

> **Development and experimental validation of CFD–PBM simulation for cooling
> crystallization using quadrature-based moment methods**
> Junjie Li, Shirun Qiu, Bo Kong
> *AIChE Journal*, 2026, e70777
> DOI: [10.1002/aic.70777](https://doi.org/10.1002/aic.70777)

The paper develops a CFD–PBM solver based on quadrature-based moment methods
(QBMM) for cooling crystallization, coupling heat and solute transport with
nucleation, growth, and agglomeration. The coupled transport–population
balance implementation is evaluated on a Taylor–Couette benchmark from the
literature and then applied to eight experiments covering different cooling
rates, seeding conditions, and agitation speeds of 250 and 350 rpm. Under a
common Saffman–Turner collision frequency, the Hounslow and Ilievski
agglomeration closures are calibrated and compared, with the Ilievski closure
giving the lower preliminary calibration error. The selected closure is
further refined by multiobjective optimization; for two experiments withheld
from the optimization, the locked parameters reproduce the main evolution of
the Sauter mean diameter, normalized particle number, and crystal size
distribution.

## What this branch adds

The crystallization code is built as an additional OpenQBMM module. It
requires a sourced OpenFOAM environment and is compiled by the top-level
`./Allwmake` together with the rest of the suite.

### Library

`src/quadratureMethods/crystallization` builds `libcrystalPopuBal`, which
contains the population balance models, the crystallization sub-models, the
solution saturation models, and the conditional moment inversion.

### Population balance models

| Model | Description |
|---|---|
| `crystalPopulationBalance` | Univariate crystal population balance in size `L`, solved with EQMOM |
| `crysImpurityPopulationBalance` | Bivariate `(L,z)` population balance; competitive impurity adsorption reduces growth and drives impurity incorporation |
| `crysImpurityPopulationBalanceX` | Bivariate `(L,x)` population balance with normalized impurity content `x = r/rMax`, closed with conditional GQMOM |
| `crysDualImpurityPopulationBalance` | Reduced `(L,z1,z2)` population balance with two dissolved impurities |
| `twoPopulationBalanceSystem` | Coupled single-crystal and agglomerate populations |

### Moment inversion

`conditionalGQMOM` is a multivariate conditional moment inversion acting on a
`RPlus` (size) and `ZeroOne` (composition) support. It uses Gauss or GQMOM in
the conditional direction and adds conditional nodes only when the
conditional moments are realizable.

### Physical sub-models

| Group | Models |
|---|---|
| Growth | `coolCrysGrowth`, `coolCrysSizeEffectGrowth`, `coolCrysAreaInhibitionGrowth`, `coolCrysGrowthDissolution`, `coolCrysBCFGrowth`, `coolCrysBirthSpreadGrowth` |
| Nucleation | `deltaNucleation`, `areaNucleation`, `CNTNucleation`, `solidContentNucleation`, `borsosPrimaryNucleation`, `visibleBoundaryFlux` |
| Agglomeration | `crystalAggregation` with turbulent, shear, and sum collision frequencies; Hounslow, Ilievski, Ilievski area-triggered, and Linnikov efficiencies; `thompsonAggregation`; `aggregationTimeModel` |
| Breakup | `tubBreakup`, `shearPowerLawBreakup` |
| Impurity adsorption | `competitiveAdsorption` |
| Impurity incorporation | `CAM`, `KubotaMullin`, `CabreraVermilyea`, `Bliznakov`, `Davey`, `slowAdsorption`, `BPS`, `Schutt`, `Quon`, `Capellades`, `Miura`, `MaedaMajumderBorsos` |
| Solution saturation | `K2SO4H2O`, `KDPH2O`, `LlysineH2O` |

### Solvers

| Solver | Description |
|---|---|
| `crysImpurityPBEFoam` | Transient incompressible flow with heat and solute transport, coupled to a bivariate `(L,z)` population balance and impurity transport |
| `crysImpurityXPBEFoam` | Same flow and transport, coupled to the normalized `(L,x)` population balance with conditional GQMOM closure |
| `crysDualImpurityPBEFoam` | Flow and transport coupled to the reduced `(L,z1,z2)` population balance with two dissolved impurities |
| `twoPopulationCrysPBEFoam` | Flow and transport coupled to the two-population system (single crystals and agglomerates) |
| `oneWayCoupledCrysPBEFoam` | `pimpleFoam`-based solver that advances the crystal population balance on a frozen flow field (one-way coupling), with temperature and solute transport |

### Tutorials

Each case under `tutorials/` has an `Allrun` script:

* `tutorials/crysImpurityPBEFoam`: `analyticGrowth`, `shearIlievski`,
  `shearIlievski3L1z`, `shearIlievski3L2z`, `taylor`
* `tutorials/crysImpurityXPBEFoam`: `analyticGrowth`, `analyticGrowthSpread`,
  `coupledGrowth`, `seededNucleationGrowth`
* `tutorials/oneWayCoupledCrysPBEFoam`: `shearIlievski`, `taylor`
* `tutorials/twoPopulationCrysPBEFoam`: `aggregationRegression`,
  `combinedFrequencySmoke`, `K2SO4Batch`

The analytic-growth cases compare the moment evolution against closed-form or
Lagrangian reference solutions; the Taylor–Couette cases are reduced
smoke-test versions of the benchmark configuration used in the paper; and the
`K2SO4Batch` case is a batch cooling crystallization case for the
two-population model with the `K2SO4H2O` saturation model.

### Build

The build procedure is the same as for OpenQBMM:

```sh
./Allwmake -j
```

with an OpenFOAM environment sourced (or, without a sourced environment,
`/usr/bin/openfoam2412 ./Allwmake -j`). Crystallization artifacts are
installed to the usual module directories, and `libcrystalPopuBal` must be on
the run-time library path before the solvers above can be run.

## Status

This branch is a research and development branch. It is not part of the
official OpenQBMM `master`; upstream `master` remains the reference for the
general code. The crystallization sources are maintained here to accompany
the paper, and the interfaces may change between commits.

## Copyright

OpenQBMM is free software. You can redistribute and modify it under the terms
of the GNU General Public License as published by the Free Software Foundation,
either version 3 of the License, or (at your option) any later version.

## Acknowledgments

The development of the OpenQBMM solver suite was sponsored by the National
Science Foundation of the United States, under the SI2 – SSE award
NSF – ACI 1440443 for the period between October 1st, 2014 and September 30th,
2019.

## How to cite

Cite OpenQBMM using the Zenodo DOI [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4007235.svg)](https://doi.org/10.5281/zenodo.4007235)

Release-specific DOIs can be found on the Zenodo webpage: click in the badge
and find the DOI of the desired version in the version list.

If you use the crystallization models of this branch, please also cite the
associated paper:

```bibtex
@article{Li2026crystallization,
  author  = {Li, Junjie and Qiu, Shirun and Kong, Bo},
  title   = {Development and experimental validation of {CFD}--{PBM}
             simulation for cooling crystallization using
             quadrature-based moment methods},
  journal = {AIChE Journal},
  year    = {2026},
  pages   = {e70777},
  doi     = {10.1002/aic.70777}
}
```

## Contact information

* Website: http://www.OpenQBMM.org
* GitHub: https://github.com/OpenQBMM
* Fork with the crystallization branch:
  https://github.com/junjieli2/OpenQBMM
