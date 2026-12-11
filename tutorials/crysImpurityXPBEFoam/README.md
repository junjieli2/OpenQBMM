# crysImpurityXPBEFoam tutorials

One-cell checks of the bivariate crystal population balance in crystal length
`L` and normalized impurity content `x = r/rMax`
(`crysImpurityPopulationBalanceX`). `r` is the impurity-to-host mass ratio of a
crystal and `rMax` an upper bound of the deposit ratio.

An impurity incorporation model supplies the growth factor `f_inh` and the
deposit ratio `r_inc` of newly deposited material:

```text
dL/dt = G_L = f_inh G_0
dx/dt = (3 G_L/L) (thetaE - x),   thetaE = r_inc/rMax
```

For a constant liquid state the nodes follow

```text
L(t) = L0 + f_inh G_0 t
x(t) = s x0 + (1 - s) thetaE,   s = (L0/L(t))^3
```

| Case | Content | Check in `validate.py` |
|---|---|---|
| `analyticGrowth` | two sizes, one composition per size; x moments of order 1; Gauss inversion in x | six moments against the analytic solution |
| `analyticGrowthSpread` | two sizes, Beta-distributed composition per size; x moments up to order 3; `GQMOM` inversion in x with three conditional nodes | ten moments against the analytic solution |
| `coupledGrowth` | four sizes, `speciesCoupled true` | conservation of host and impurity between liquid and crystals; twelve moments against a direct integration of the coupled node equations |
| `seededNucleationGrowth` | pure seed crystals (`x0 = 0`) + simultaneous nucleation (`deltaNucleation`) and growth (`speciesCoupled true`, 20 moments, `GQMOM` in x) | host and impurity conservation; 20 moments against coupled Lagrangian MOC; bimodal size and size-inhomogeneous impurity distribution |

Run `./Allrun` in a case directory. It cleans the case, runs `blockMesh` and
`crysImpurityXPBEFoam`, and then `python3 validate.py` (standard library only).

## Moment set and inversion

For `nNodes = [nL, nx]` and x moments up to order `K` (`1 <= K <= 2 nx - 1`):

- size moments `(p 0)`, `p = 0 .. 2 nL - 1`;
- mixed moments `(p k)`, `p = 0 .. nL - 1`, `k = 1 .. K`.

The inversion type is `conditionalGQMOM` with `supports (RPlus ZeroOne)`. It
uses the existing univariate inversions: `Gauss` for the size and `Gauss` or
`GQMOM` for x. `GQMOM` adds conditional nodes only when at least four
conditional moments are realizable, so it needs `K >= 3`. A conditional
distribution without spread is represented by one node at the conditional
mean.

`speciesCoupled true` needs the moment `(3 1)`, hence `nL >= 4`: the impurity
taken up by the crystals is `rhop kv rMax d(mu_31)/dt`.

Set `DebugSwitches { conditionalGQMOM 1; }` in `controlDict` to print the nodes
of every inversion.

## Impurity incorporation models

Selected with `impurityIncorporationModel` in `impurityCoeffs`.

| Type | Growth factor | Deposit ratio |
|---|---|---|
| `CAM` | `1 - theta`, `theta = Ki Ci/(Ki Ci + Ks C + 1)` | `C theta` |
| `KubotaMullin` | `max(1 - beta theta/(T sigma), 0)` | `C theta` |
| `CabreraVermilyea` | `sqrt(max(1 - 2 beta theta/(T sigma), 0))` | `C theta` |
| `Bliznakov` | `1 - (1 - G_R/G_0) theta` | `C theta` |
| `Davey` | `1 - theta`, `theta = K X/(1 + K X)`, `K = exp(-deltaG/(R T))` | `C theta` |
| `slowAdsorption` | `max(1 - alpha thetaC, 0)` | `C thetaC` |
| `BPS` | from `inhibitionModel`, else 1 | `k_eff(G_L) Ci/C` |
| `Schutt` | from `inhibitionModel`, else 1 | BPS with `k_eq = (xHsat/xIsat) exp(-deltaH/(R T))` |
| `Quon` | from `inhibitionModel`, else 1 | `(a Ci/(Ci + C) + b) Ci/C` |
| `Capellades` | from `inhibitionModel`, else 1 | `(a G_L + b) Ci/C` |
| `Miura` | from `inhibitionModel`, else 1 | `K(S) Ci/C` |
| `MaedaMajumderBorsos` | from `inhibitionModel`, else 1 | `chiC/(1 - chiC) Mi/Mh` |

`C = eta rhoi surfaceFactor/(3 rhop kv)` and `rMax = C` for the adsorption
models; the partition models require `rMax`. The run stops with a message if
`r_inc` exceeds `rMax`.

Any model accepts `inclusion { epsOcc ...; }`, which adds `epsOcc Ci/rhop` to
the deposit ratio (mother-liquor inclusion). A partition model accepts an
`inhibitionModel { ... }` sub-dictionary with an adsorption model that supplies
the growth factor.

The pure-solution laws of Kubota, Yokota and Mullin (1997) are the growth
models `coolCrysBCFGrowth` (`A sigma^2 tanh(B/sigma)`) and
`coolCrysBirthSpreadGrowth` (`A sigma^(5/6) exp(-B/sigma)`), used with
`KubotaMullin`.

`slowAdsorption` keeps one coverage per cell, not per crystal; see the class
description.
