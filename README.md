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

## Crystallization extension

The crystallization models (`libcrystallizationModels`), unified solver
(`crystallizationFoam`), and tutorials (`tutorials/crystallizationFoam/`) on
the `develop/crystallization` branch are supported by:

> **Development and experimental validation of CFD–PBM simulation for cooling
> crystallization using quadrature-based moment methods**
> Junjie Li, Shirun Qiu, Bo Kong
> *AIChE Journal*, 2026, e70777
> [https://aiche.onlinelibrary.wiley.com/doi/abs/10.1002/aic.70777](https://aiche.onlinelibrary.wiley.com/doi/abs/10.1002/aic.70777)

See `applications/solvers/multiphase/crystallization/README.md` for details on the
crystallization models, solver options, and tutorials.


## Copyright

OpenQBMM is free software. You can redistribute it and modify it under the
terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

## Acknowledgments

The development of the OpenQBMM solver suite was sponsored by the National
Science Foundation of the United States, under the SI2 – SSE award
NSF – ACI 1440443 for the period between October 1st, 2014 and September 30th,
2019. 

## How to cite

Cite OpenQBMM using the Zenodo DOI [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4007235.svg)](https://doi.org/10.5281/zenodo.4007235)

Release-specific DOIs can be found on the Zenodo webpage: click in the badge
and find the DOI of the desired version in the version list.

If you use the crystallization models or `crystallizationFoam`, please also
cite:

```bibtex
@article{Li2026crystallization,
  author  = {Li, Junjie and Qiu, Shirun and Kong, Bo},
  title   = {Development and experimental validation of {CFD}--{PBM}
             simulation for cooling crystallization using
             quadrature-based moment methods},
  journal = {AIChE Journal},
  year    = {2026},
  pages   = {e70777},
  doi     = {10.1002/aic.70777},
  url     = {https://aiche.onlinelibrary.wiley.com/doi/abs/10.1002/aic.70777}
}
```

## Contact information

* Website: http://www.OpenQBMM.org
* GitHub: https://github.com/OpenQBMM
