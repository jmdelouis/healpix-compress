# Paper numbers (common RMSE reference)

- regions: **40**, codecs: zfp, sz3, jpeg2000_lossy, jpegxl_lossy, dwt_zstd
- raw ratio HPX / (UTM x gamma=1.3): **1.988** (gamma=1: 2.584)
- multiple-testing family: 8 targets
- 16-bit requantization floor: HPX 9.05e-06, UTM 6.47e-06 (the image codecs are fed a 16-bit tile, so their `lossless` points are lossless after that step, not bit-exact)

## Ratios (oracle codec, per region)

| protocol | target | n | median | range | p | p_Holm |
|---|---|---|---|---|---|---|
| rmse | 0.0001 | 39 | 1.465 | [0.686, 1.824] | 0.0000 | 0.0000 |
| rmse | 0.0003 | 39 | 1.274 | [0.593, 1.488] | 0.0000 | 0.0000 |
| rmse | 0.001 | 38 | 1.070 | [0.431, 1.718] | 0.0357 | 0.0357 |
| rmse | 0.003 | 37 | 0.909 | [0.384, 1.129] | 0.0001 | 0.0002 |
| rmse | 0.01 | 32 | 0.809 | [0.628, 1.026] | 0.0000 | 0.0000 |
| budget | 0.1 | 38 | 2.727 | [2.273, 5.147] | 0.0000 | 0.0000 |
| budget | 0.05 | 39 | 1.115 | [0.905, 1.727] | 0.0000 | 0.0000 |
| budget | 0.02 | 40 | 0.874 | [0.736, 1.123] | 0.0000 | 0.0000 |

## Censoring (fraction of regions where the target is bracketed
on both grids; the rest are conservative bounds, not estimates)

- rmse 0.0001: 98% bracketed
- rmse 0.0003: 98% bracketed
- rmse 0.001: 95% bracketed
- rmse 0.003: 92% bracketed
- rmse 0.01: 80% bracketed
- budget 0.2: 60% bracketed
- budget 0.1: 95% bracketed
- budget 0.05: 98% bracketed
- budget 0.02: 100% bracketed

## Intrinsic gap (gamma=1) and critical overhead

- RMSE 0.0001: gap +90%, gamma* = 1.90
- RMSE 0.0003: gap +66%, gamma* = 1.66
- RMSE 0.001: gap +39%, gamma* = 1.39
- RMSE 0.003: gap +18%, gamma* = 1.18
- RMSE 0.01: gap +5%, gamma* = 1.05

## Encoded settings alone, no interpolation (gamma=1)

| target | n | median | total | HPX smaller | p | error reached HPX / UTM |
|---|---|---|---|---|---|---|
| 0.0001 | 39 | 2.035 | 2.028 | 1/39 | 0.000 | 7.97e-05 / 8.02e-05 |
| 0.0003 | 39 | 1.762 | 1.813 | 1/39 | 0.000 | 2.37e-04 / 2.99e-04 |
| 0.001 | 38 | 1.309 | 1.388 | 4/38 | 0.000 | 8.38e-04 / 7.90e-04 |
| 0.003 | 37 | 1.151 | 1.244 | 9/37 | 0.000 | 2.63e-03 / 2.66e-03 |
| 0.01 | 32 | 1.031 | 1.036 | 11/32 | 0.443 | 9.18e-03 / 8.88e-03 |

## Typical region against archive volume (gamma=1)

| target | n | median of ratios [95%] | ratio of sums [95%] |
|---|---|---|---|
| 0.0001 | 39 | 1.904 [1.833, 1.971] | 1.953 [1.892, 2.010] |
| 0.0003 | 39 | 1.656 [1.571, 1.715] | 1.702 [1.639, 1.758] |
| 0.001 | 38 | 1.391 [1.304, 1.502] | 1.451 [1.388, 1.501] |
| 0.003 | 37 | 1.182 [1.109, 1.279] | 1.271 [1.218, 1.314] |
| 0.01 | 32 | 1.051 [0.994, 1.112] | 1.035 [1.003, 1.073] |

## HEALPix regime (latitude)

- rmse:0.0001: Spearman rho=-0.036 (p=0.830, Holm=1.000), belt 1.928 vs cap 1.886 (p=0.704, Holm=1.000)
    given the spectral slope beta: partial rho=-0.034 (p=0.838, n=39); rho(beta, |lat|)=0.040 (p=0.810); rho(beta, ratio)=-0.033
- rmse:0.0003: Spearman rho=-0.038 (p=0.818, Holm=1.000), belt 1.659 vs cap 1.646 (p=0.583, Holm=1.000)
    given the spectral slope beta: partial rho=-0.037 (p=0.827, n=39); rho(beta, |lat|)=0.040 (p=0.810); rho(beta, ratio)=-0.036
- rmse:0.001: Spearman rho=0.148 (p=0.376, Holm=1.000), belt 1.388 vs cap 1.409 (p=0.148, Holm=0.739)
    given the spectral slope beta: partial rho=0.154 (p=0.364, n=38); rho(beta, |lat|)=0.036 (p=0.832); rho(beta, ratio)=-0.130
- rmse:0.003: Spearman rho=0.104 (p=0.540, Holm=1.000), belt 1.145 vs cap 1.199 (p=0.307, Holm=0.922)
    given the spectral slope beta: partial rho=0.110 (p=0.523, n=37); rho(beta, |lat|)=0.029 (p=0.867); rho(beta, ratio)=-0.157
- rmse:0.01: Spearman rho=0.317 (p=0.077, Holm=0.537), belt 0.994 vs cap 1.117 (p=0.008, Holm=0.057)
    given the spectral slope beta: partial rho=0.323 (p=0.076, n=32); rho(beta, |lat|)=0.000 (p=0.998); rho(beta, ratio)=0.191
- budget:0.1: Spearman rho=0.115 (p=0.493, Holm=1.000), belt 8.327 vs cap 9.041 (p=0.183, Holm=0.739)
    given the spectral slope beta: partial rho=0.112 (p=0.510, n=38); rho(beta, |lat|)=0.043 (p=0.800); rho(beta, ratio)=0.078
- budget:0.05: Spearman rho=0.187 (p=0.254, Holm=1.000), belt 2.271 vs cap 2.309 (p=0.118, Holm=0.708)
    given the spectral slope beta: partial rho=0.182 (p=0.274, n=39); rho(beta, |lat|)=0.049 (p=0.767); rho(beta, ratio)=0.148
- budget:0.02: Spearman rho=0.510 (p=0.001, Holm=0.006), belt 1.080 vs cap 1.206 (p=0.003, Holm=0.021)
    given the spectral slope beta: partial rho=0.533 (p=0.000, n=40); rho(beta, |lat|)=0.048 (p=0.768); rho(beta, ratio)=0.388

## Codec ranking (HEALPix side)

- 397 operating points, wins sum to the same number
- jpegxl_lossy: 311 wins / 397 evaluable, mean rank 1.61
- zfp: 31 wins / 375 evaluable, mean rank 4.57
- jpeg2000_lossy: 22 wins / 397 evaluable, mean rank 2.39
- sz3: 21 wins / 397 evaluable, mean rank 2.87
- dwt_zstd: 12 wins / 397 evaluable, mean rank 3.54

## HEALPix representation floor (common reference)

- median 1.908e-05, range [1.763e-06, 1.534e-03] over 40 regions
- every target RMSE below this floor is unreachable on the HEALPix side by construction and must be reported as such.
