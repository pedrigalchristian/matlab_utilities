# MATLAB Utilities

Personal MATLAB helpers for linear algebra, state-space control and optimal
control, plus third-party numerical tools I rely on. Moved from
`iCloud Drive/Documents/MATLAB/utilities`.

## Setup

Add the whole tree to the MATLAB path, for example in `startup.m`:

```matlab
addpath(genpath(fullfile(getenv('HOME'), 'Dev', 'utilities', 'matlab_utilities')));
```

`genpath` skips `@class` folders but adds their parent folders, which is
what MATLAB needs to find the classes.

## Contents

### `linear_algebra/`

| Function | Purpose |
|---|---|
| `normc(V)` | Scale each column by its largest entry (e.g. eigenvectors) |
| `Convert2Symmetric(A)` | Symmetric matrix built from the lower triangle of `A` (numeric or symbolic) |
| `GetIndicesOfSymmetricMatrix(n)` | Linear indices of the n(n+1)/2 independent entries of a symmetric matrix |
| `extUnaMat(A, B, C, u)` | Reorder a state-space model into accessible and inaccessible states (for reduced-order observers) |

### `optimal_control/`

| Class | Purpose |
|---|---|
| `@BasicOptimalControlLaw` | Derives the Hamiltonian, state, costate, stationarity and transversality conditions of an optimal control problem symbolically |
| `@LQRWrapper` | Finite-horizon LQR regulator and tracker for LTI or LTV systems: solves the Riccati equations backward and simulates the closed loop |

Each class has an `Examples/` folder (minimum-time, Zermelo's problem,
LTI/LTV regulator and tracking, and a CACC vehicle platoon).
Requires the Symbolic Math Toolbox.

### `misc/`

- `ReturnToStartingDirectory`: `cd` to the MATLAB home folder (the path is
  hard-coded; edit it for another machine).

### `third_party/`

Code written by others. Kept unmodified with its original license.

| Folder | What it is | Author and license |
|---|---|---|
| `spectral_methods/lgwt.m`, `lglnodes.m`, `lgrnodes.m` | Legendre-Gauss, Gauss-Lobatto and Gauss-Radau nodes and weights | Greg von Winckel (2004), MATLAB File Exchange |
| `spectral_methods/lepoly.m` | Legendre polynomial and its derivative | Spectral-methods course code (2011); author not given in the file |
| `@lagrangepoly` | Lagrange interpolation polynomial | Daniel Ellis, BSD license ([File Exchange 13151](https://www.mathworks.com/matlabcentral/fileexchange/13151-lagrange-interpolator-polynomial)) |
| `@routh_hurwitz` | Routh array for numeric or symbolic polynomials | Carlos Mario Velez Sanchez, BSD license ([File Exchange 33926](https://www.mathworks.com/matlabcentral/fileexchange/33926-routh-s-array-in-symbolic-way)) |
| `c2d_euler` | Continuous-to-discrete transfer functions using the Euler methods (v2.2.2) | Tamas Kis, MIT license |
| `robotics_toolbox_v7` | Robotics Toolbox for MATLAB, release 7 (2002) | Peter I. Corke |
| `basic-multiple-interval-pseudospectral` | Multiple-interval pseudospectral optimal control examples (git submodule) | [Daniel R. Herber](https://github.com/danielrherber/basic-multiple-interval-pseudospectral) |

After cloning, fetch the submodule with
`git submodule update --init`.

## Notes

- `normc` shadows the Deep Learning Toolbox function of the same name.
- `extUnaMat` computes `P*A*P`, which equals the correct similarity
  transform `P*A*P'` only when the reordering is its own inverse (e.g.
  `u = 2` with three states) but not otherwise (e.g. `u = 1` with three
  states). See the function help.
- Not copied from iCloud: MATLAB autosave files (`*.asv`, now ignored),
  the `.zip` downloads of `routh_hurwitz` and `c2d_euler` (their extracted
  folders are here), and the Robotics Toolbox's CVS metadata.
