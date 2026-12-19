# The common-reference verdict under two readers

- floors: nearest 4.038e-03, bilinear 1.988e-03
- a target is reported when bracketed on both grids for >= 75% of regions

| target | nearest n | nearest median | p_Holm | bilinear n | bilinear median | p_Holm | gamma* (bilinear) |
|---|---|---|---|---|---|---|---|
| budget 0.02 | 40 | 1.500 | 7.3e-12 | 40 | 1.115 | 6.4e-06 | 1.47 |
| budget 0.05 | 39 | 4.045 | 1.1e-11 | 39 | 2.505 | 1.5e-11 | 5.12 |
| budget 0.1 | 38 | 32.423 | 1.5e-11 | 38 | 19.309 | 2.2e-11 | 62.64 |
| budget 0.2 | 24 | 1039.535 (censored) | nan | 25 | 630.108 (censored) | nan | --- |
| budget 0.4 | 0 | nan (censored) | nan | 0 | nan (censored) | nan | --- |
| rmse 0.0001 | 0 | nan (censored) | nan | 0 | nan (censored) | nan | --- |
| rmse 0.0003 | 2 | 2.002 (censored) | nan | 3 | 1.489 (censored) | nan | --- |
| rmse 0.001 | 7 | 1.665 (censored) | nan | 10 | 1.247 (censored) | nan | --- |
| rmse 0.003 | 12 | 1.034 (censored) | nan | 23 | 1.082 (censored) | nan | --- |
| rmse 0.01 | 31 | 1.088 | 0.11 | 32 | 0.891 | 0.0018 | 1.16 |

## PSF-aware tile read through its own forward operator (floor 1.908e-05)

| target | n | median | p_Holm | ratio at gamma = 1 |
|---|---|---|---|---|
| budget 0.02 | 40 | 0.874 | 6e-08 | 1.147 |
| budget 0.05 | 39 | 1.115 | 6.2e-07 | 2.302 |
| budget 0.1 | 38 | 2.727 | 5.8e-11 | 8.586 |
| budget 0.2 | 24 | 14.374 (censored) | nan | 48.848 |
| budget 0.4 | 0 | nan (censored) | nan | nan |
| rmse 0.0001 | 39 | 1.465 | 6.7e-09 | 1.904 |
| rmse 0.0003 | 39 | 1.274 | 5.8e-07 | 1.656 |
| rmse 0.001 | 38 | 1.070 | 0.036 | 1.391 |
| rmse 0.003 | 37 | 0.909 | 0.00024 | 1.182 |
| rmse 0.01 | 32 | 0.809 | 6.5e-09 | 1.051 |

- at the 2% budget the interpolating read moves the ratio from 1.50 to 1.11; native UTM still leads (p_Holm 6.4e-06)
- at RMSE 0.01 the two grids reach parity under the interpolating read: 0.891, p_Holm 0.00, n=32; intrinsic ratio 1.16, so gamma* = 1.16 sits at the illustrative 1.30