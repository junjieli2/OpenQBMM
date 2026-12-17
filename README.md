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

OpenQBMM is a suite of solvers to simulate turbulent reacting flows and
polydisperse multiphase flows using Quadrature-Based Moment Methods (QBMM)
based on OpenFOAM®. For additional details, please visit our website at
[www.openqbmm.org](http://www.openqbmm.org).

> **Note:** this branch (`develop/crystallization`) is the crystallization
> simulation branch of the fork, aligned with OpenQBMM 18 (`master` /
> `development-openfoam.com`). It adds the crystal population balance models
> and unified crystallization solver described below, and is tested with
> OpenFOAM v2412 and v2606 (openfoam.com, ESI line).

## Associated publication

The crystallization implementation in this branch is described in:

> **Development and experimental validation of CFD–PBM simulation for cooling
> crystallization using quadrature-based moment methods**
> Junjie Li, Shirun Qiu, Bo Kong
> *AIChE Journal*, 2026, e70777
> DOI: [10.1002/aic.70777](https://doi.org/10.1002/aic.70777)

## What this branch adds

The crystallization code is built as an additional OpenQBMM module. It
requires a sourced OpenFOAM environment and is compiled by the top-level
`./Allwmake` together with the rest of the suite.

### Library

`applications/solvers/crystallization/crystallizationModels` builds
`libcrystallizationModels`, which contains the unified
`crystallizationPopulationBalanceModel` base class, the five crystal
population balance models, the crystallization sub-models, and the solution
saturation models. Generic multivariate scalar field moment inversion
(`basicMultivariateFieldMomentInversion`), `conditionalGQMOM`, and
`multivariateFirstOrderKineticScalar` advection live under
`src/quadratureMethods/`.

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

### Solver

| Solver | Description |
|---|---|
| `crystallizationFoam` | Unified transient incompressible PIMPLE solver (supporting dynamic meshes, optional frozen flow via `solveFlow false`, transported or prescribed temperature, conservative Euler solute and optional dissolved-impurity transport) coupled at run time to all five crystallization population balance models (`crystal`, `crysImpurityPopulationBalance`, `crysImpurityPopulationBalanceX`, `crysDualImpurityPopulationBalance`, `twoPopulationBalanceSystem`). |

### Tutorials

Each case under `tutorials/crystallizationFoam/` has executable `Allrun` and
`Allclean` scripts (plus quantitative `validate.py` checks where applicable):

* Univariate (`crystal`): `univariateBatch`
* Bivariate `(L,z)` (`crysImpurityPopulationBalance`): `bivariateAnalyticGrowth`,
  `bivariateBatch`, `bivariateBatch3L2z`, `bivariateTaylorCouette`
* Bivariate `(L,x)` CGQMOM (`crysImpurityPopulationBalanceX`):
  `bivariateXAnalyticGrowth`, `bivariateXAnalyticGrowthSpread`,
  `bivariateXCoupledGrowth`, `bivariateXSeededNucleationGrowth`
* Dual-impurity `(L,z1,z2)` (`crysDualImpurityPopulationBalance`):
  `dualImpurityBatch`
* Two-population (`twoPopulationBalanceSystem`): `twoPopulationAggregation`,
  `twoPopulationCombinedFrequency`, `twoPopulationK2SO4Batch`

The analytic-growth and coupled cases compare the moment evolution against
closed-form or method-of-characteristics reference solutions;
`bivariateTaylorCouette` is a reduced smoke-test version of the rotating
Taylor–Couette benchmark; and `twoPopulationK2SO4Batch` is a batch cooling
crystallization case for the two-population model with `K2SO4H2O`.

### Build

The build procedure is the same as for OpenQBMM:

```sh
./Allwmake -j
```

with an OpenFOAM environment sourced (or, without a sourced environment,
`/usr/bin/openfoam2606 ./Allwmake -j`). Crystallization artifacts are
installed to the usual module directories, and `libcrystallizationModels` must
be on the run-time library path before `crystallizationFoam` is run.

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
