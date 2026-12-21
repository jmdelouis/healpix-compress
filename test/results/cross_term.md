# Is the compression error orthogonal to the transfer error?

- regions: 40, kernels: clough_tocher, codecs: jpeg2000_lossy, zfp
- operating points: 2240

- transfer error reproduces the published measurement to 1.5e-11% at worst over 1120 (region, kernel) pairs

## rho by transfer and reference

| kernel | reference | n | median rho | 10th | 90th | share |rho| > 0.1 |
|---|---|---|---|---|---|---|
| `clough_tocher` | latent | 1120 | +0.061 | -0.007 | +0.317 | 48% |
| `clough_tocher` | observed | 1120 | -0.041 | -0.184 | +0.001 | 27% |

## what the quadrature assumption costs, near the reported kappa values

| kernel | reference | kappa | n | measured | quadrature | difference |
|---|---|---|---|---|---|---|
| `clough_tocher` | latent | ~0.1 | 65 | +0.6% | +0.6% | +0.1 pt |
| `clough_tocher` | latent | ~0.2 | 92 | +3.4% | +2.2% | +1.2 pt |
| `clough_tocher` | latent | ~0.5 | 146 | +20.4% | +12.6% | +7.9 pt |
| `clough_tocher` | latent | ~1 | 249 | +58.4% | +43.5% | +14.9 pt |
| `clough_tocher` | observed | ~0.1 | 35 | +0.4% | +0.4% | +0.0 pt |
| `clough_tocher` | observed | ~0.2 | 61 | +1.9% | +2.6% | -0.7 pt |
| `clough_tocher` | observed | ~0.5 | 72 | +10.9% | +15.8% | -4.9 pt |
| `clough_tocher` | observed | ~1 | 116 | +27.6% | +40.7% | -13.1 pt |

- `clough_tocher` against the latent field: median $\rho$ = +0.061; quadrature **understates** the inflation, by at most 14.9 percentage points (at $\kappa\approx1$). Quadrature therefore understates the damage and Section V-H cannot use it as written.
- `clough_tocher` against the observed field: median $\rho$ = -0.041; quadrature **overstates** the inflation, by at most 13.1 percentage points (at $\kappa\approx1$). Quadrature is therefore a conservative bound on the damage, and Section V-H can say so.