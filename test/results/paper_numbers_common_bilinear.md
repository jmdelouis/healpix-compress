# Paper numbers (common RMSE reference)

- regions: **40**, codecs: zfp, sz3, jpeg2000_lossy, jpegxl_lossy, dwt_zstd
- raw ratio HPX / (UTM x gamma=1.3): **1.988** (gamma=1: 2.584)
- multiple-testing family: 4 targets
- 16-bit requantization floor: HPX 5.79e-06, UTM 6.47e-06 (the image codecs are fed a 16-bit tile, so their `lossless` points are lossless after that step, not bit-exact)

## Ratios (oracle codec, per region)

| protocol | target | n | median | range | p | p_Holm |
|---|---|---|---|---|---|---|
| rmse | 0.01 | 32 | 0.891 | [0.625, 1.462] | 0.0018 | 0.0018 |
| budget | 0.1 | 38 | 19.309 | [12.966, 106.548] | 0.0000 | 0.0000 |
| budget | 0.05 | 39 | 2.505 | [1.795, 15.228] | 0.0000 | 0.0000 |
| budget | 0.02 | 40 | 1.115 | [0.893, 18.885] | 0.0000 | 0.0000 |

## Censoring (fraction of regions where the target is bracketed
on both grids; the rest are conservative bounds, not estimates)

- rmse 0.0003: 8% bracketed
- rmse 0.001: 25% bracketed
- rmse 0.003: 57% bracketed
- rmse 0.01: 80% bracketed
- budget 0.2: 62% bracketed
- budget 0.1: 95% bracketed
- budget 0.05: 98% bracketed
- budget 0.02: 100% bracketed

## Intrinsic gap (gamma=1) and critical overhead

- RMSE 0.01: gap +16%, gamma* = 1.16

## Encoded settings alone, no interpolation (gamma=1)

| target | n | median | total | HPX smaller | p | error reached HPX / UTM |
|---|---|---|---|---|---|---|
| 0.01 | 32 | 1.075 | 1.306 | 5/32 | 0.000 | 9.10e-03 / 8.88e-03 |

## Typical region against archive volume (gamma=1)

| target | n | median of ratios [95%] | ratio of sums [95%] |
|---|---|---|---|
| 0.01 | 32 | 1.159 [1.113, 1.239] | 1.323 [1.243, 1.404] |

## HEALPix regime (latitude)

- rmse:0.01: Spearman rho=0.109 (p=0.552, Holm=0.552), belt 1.153 vs cap 1.165 (p=0.290, Holm=0.290)
    given the spectral slope beta: partial rho=0.058 (p=0.758, n=32); rho(beta, |lat|)=-0.115 (p=0.530); rho(beta, ratio)=-0.525
- budget:0.1: Spearman rho=0.447 (p=0.005, Holm=0.010), belt 51.961 vs cap 73.141 (p=0.001, Holm=0.003)
    given the spectral slope beta: partial rho=0.477 (p=0.003, n=38); rho(beta, |lat|)=-0.051 (p=0.759); rho(beta, ratio)=0.261
- budget:0.05: Spearman rho=0.531 (p=0.001, Holm=0.002), belt 4.459 vs cap 5.848 (p=0.001, Holm=0.003)
    given the spectral slope beta: partial rho=0.592 (p=0.000, n=39); rho(beta, |lat|)=-0.040 (p=0.809); rho(beta, ratio)=0.383
- budget:0.02: Spearman rho=0.523 (p=0.001, Holm=0.002), belt 1.295 vs cap 1.606 (p=0.002, Holm=0.003)
    given the spectral slope beta: partial rho=0.591 (p=0.000, n=40); rho(beta, |lat|)=-0.042 (p=0.795); rho(beta, ratio)=0.404

## Codec ranking (HEALPix side)

- 280 operating points, wins sum to the same number
- jpeg2000_lossy: 156 wins / 280 evaluable, mean rank 1.70
- sz3: 50 wins / 280 evaluable, mean rank 2.52
- jpegxl_lossy: 48 wins / 280 evaluable, mean rank 2.97
- dwt_zstd: 13 wins / 280 evaluable, mean rank 3.35
- zfp: 13 wins / 258 evaluable, mean rank 4.41

## HEALPix representation floor (common reference)

- median 1.988e-03, range [1.211e-04, 6.738e-03] over 40 regions
- every target RMSE below this floor is unreachable on the HEALPix side by construction and must be reported as such.
