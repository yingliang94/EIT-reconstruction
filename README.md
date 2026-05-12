# EIT Reconstruction — CG-P1 Solver
## File Inventory

### MATLAB functions (all present)
| File | Role |
|------|------|
| `run_EIT_test.m` | Top-level test script — start here |
| `FISTAtenAD1N.m` | FISTA optimiser with TV regularisation |
| `CG.m` | CG-P1 forward solver (Complete Electrode Model) |
| `CGM.m` | Sensitivity matrix builder: dA/d(sigma_i) |
| `big_U_find.m` | Forward solve → electrode voltages |
| `fone.m` | Data fidelity for one current pattern |
| `gradfone.m` | Adjoint gradient for one current pattern |
| `ften.m` | Total data fidelity (10 patterns) |
| `gradftenN.m` | Total gradient (10 patterns) |
| `FFten1.m` | Full objective F = f + g |
| `Qten1N.m` | Quadratic surrogate Q_L for backtracking |
| `pten1N.m` | Proximal gradient step |
| `g1.m` | TV regularisation term |
| `trans1.m` | NT-vector → (n x 2n) matrix |
| `itrans1.m` | (n x 2n) matrix → NT-vector |
| `convert_mesh.m` | Prolongate conductivity coarse→fine (x4) |
| `surftri_forWG.m` | Triangle mesh surface plot |

---

## MISSING: Mesh .mat files

These must be generated with your mesh generator and placed on the MATLAB path.
Each file must contain the variables:

| Variable | Description |
|----------|-------------|
| `node`     | (NN x 2) node coordinates |
| `elem`     | (NT x 3) element connectivity (node indices) |
| `edge`     | (NE x 2) edge connectivity |
| `ele2edge` | (NT x 3) element-to-edge map |
| `LE`       | (nLE x 5) electrode edge table: [node1, node2, ?, edge_idx, electrode_id] |
| `NT`       | scalar: number of elements |
| `NE`       | scalar: number of edges |
| `l`        | scalar: number of electrodes (= 16) |
| `NL`       | (l x 4) electrode endpoint coordinates [x1,y1,x2,y2] |

| File | NT (elements) | Grid |
|------|:---:|------|
| `WGmesh16e38.mat` | 128 | 8x8 squares → 128 triangles |
| `WGmesh16e48.mat` | 512 | 16x16 squares → 512 triangles ← **start here** |
| `WGmesh16e58.mat` | 2048 | 32x32 squares → 2048 triangles |
| `WGmesh16e68.mat` | 8192 | 64x64 squares → 8192 triangles |
| `WGmesh16e78.mat` | 32768 | 128x128 squares → 32768 triangles |

---

## MISSING: Third-party TV toolbox

`prox_tv1` and `norm_tv1` are required. Install UNLocBoX:

```
git clone https://github.com/epfl-lts2/unlocbox.git
```
Then in MATLAB:
```matlab
addpath(genpath('path/to/unlocbox'));
unlocbox_install;
```
`prox_tv1` and `norm_tv1` map directly to UNLocBoX's `prox_tv` and `norm_tv`.
If the function names differ, add thin wrappers:

```matlab
% prox_tv1.m
function [sol, info] = prox_tv1(x, gamma, param)
    [sol, info] = prox_tv(x, gamma, param);
end

% norm_tv1.m
function n = norm_tv1(x, wx, wy)
    param.weights = [wx, wy];
    n = norm_tv(x, param);
end
```

---

## Quick Start

```matlab
% 1. Add UNLocBoX to path
addpath(genpath('path/to/unlocbox'));

% 2. Add mesh .mat files to path
addpath('path/to/mesh/files');

% 3. Run
run_EIT_test
```

## Algorithm Overview

```
run_EIT_test
    └── FISTAtenAD1N(x0, z_true, iters, lambda)
            ├── big_U_find   →  CG (forward solve, 10 patterns)
            ├── CGM          →  sensitivity matrices sparse_i
            └── per iteration:
                    ├── pten1N   (proximal gradient step)
                    │     ├── gradftenN  →  gradfone  →  CG (adjoint)
                    │     └── prox_tv1   (TV proximal, UNLocBoX)
                    ├── FFten1   (check F = f + g)
                    └── Qten1N   (check quadratic surrogate)
```
