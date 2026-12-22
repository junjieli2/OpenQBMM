# Crystallization Models and Solver

This directory provides the crystallization library
(`libcrystallizationModels.so`) and unified transient CFD-PBE solver
(`crystallizationFoam`) for OpenQBMM.

## Structure

- `src/quadratureMethods/populationBalanceModels/` (`libpopulationBalance.so`)
  - `crystallizationPopulationBalanceModel`: abstract base class extending
    `populationBalanceModel` with conservative solid-liquid solute and optional
    dissolved-impurity coupling.
  - `twoPopulationBalanceSystem`: coupled single-crystal and agglomerate
    populations. Local source stages update only the current cell. The
    explicit Euler integrator stops on an unrealizable step, while the
    adaptive integrator retries with a smaller step.
- `crystallizationModels/` (`libcrystallizationModels.so`)
  - `solutionSaturationModels`: `K2SO4H2O`, `KDPH2O`, `LlysineH2O`.
  - `subModels`: crystallization growth, nucleation, aggregation (including
    Hounslow, Ilievski, Linnikov, Thompson, and composite collision frequency
    models), breakup, competitive impurity adsorption, and impurity
    incorporation models (`CAM`, `BPS`, `Davey`, `Miura`, `KubotaMullin`,
    `CabreraVermilyea`, `Bliznakov`, `Schutt`, `Quon`, `Capellades`,
    `MaedaMajumderBorsos`, `slowAdsorption`).
  - Four additional runtime-selectable population balance models
    - `crystal`: univariate crystal size distribution $L$;
    - `crysImpurityPopulationBalance`: bivariate $(L, z)$ crystal and
      normalized incorporated-impurity mass PBE (single impurity `Ci`);
    - `crysImpurityPopulationBalanceX`: bivariate $(L, x)$ crystal and
      normalized impurity content ratio PBE with conditional GQMOM closure
      (single impurity `Ci`);
    - `crysDualImpurityPopulationBalance`: reduced trivariate $(L, z_1, z_2)$
      crystal PBE with two dissolved impurities (`Ci1`, `Ci2`).
- `crystallizationFoam`:
  - Unified transient incompressible PIMPLE solver supporting dynamic meshes,
    optional frozen flow (`solveFlow false` in `PIMPLE`), transported or
    prescribed temperature (`temperatureMode transport|prescribed`),
    conservative Euler species coupling for solute `C` and any model-required
    dissolved impurities, and runtime selection of all five crystallization
    population balance models via `constant/populationBalanceProperties`.

## Tutorials

Ready-to-run tutorials and quantitative validation scripts are provided under
`tutorials/crystallizationFoam/`.

Run `./Allrun --check-parallel` in `twoPopulationAggregation` to check the
serial reference, valid and invalid Euler steps, and a three-cell mesh
split unevenly across two MPI ranks. The default `./Allrun` skips MPI.
