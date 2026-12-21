# Paper numbers (common RMSE reference)

- regions: **40**, codecs: zfp, sz3, jpeg2000_lossy, jpegxl_lossy, dwt_zstd
- raw ratio HPX / (UTM x gamma=1.3): **1.988** (gamma=1: 2.584)
- multiple-testing family: 4 targets
- 16-bit requantization floor: HPX 5.79e-06, UTM 6.47e-06 (the image codecs are fed a 16-bit tile, so their `lossless` points are lossless after that step, not bit-exact)

## Ratios (oracle codec, per region)

| protocol | target | n | median | range | p | p_Holm |
|---|---|---|---|---|---|---|
| rmse | 0.01 | 31 | 1.088 | [0.626, 3.592] | 0.1066 | 0.1066 |
| budget | 0.1 | 38 | 32.423 | [18.353, 162.814] | 0.0000 | 0.0000 |
| budget | 0.05 | 39 | 4.045 | [2.400, 23.240] | 0.0000 | 0.0000 |
| budget | 0.02 | 40 | 1.500 | [1.076, 30.123] | 0.0000 | 0.0000 |

## Censoring (fraction of regions where the target is bracketed
on both grids; the rest are conservative bounds, not estimates)

- rmse 0.001: 18% bracketed
- rmse 0.003: 30% bracketed
- rmse 0.01: 78% bracketed
- budget 0.2: 60% bracketed
- budget 0.1: 95% bracketed
- budget 0.05: 98% bracketed
- budget 0.02: 100% bracketed

## Intrinsic gap (gamma=1) and critical overhead

- RMSE 0.01: gap +41%, gamma* = 1.41

## Encoded settings alone, no interpolation (gamma=1)

| target | n | median | total | HPX smaller | p | error reached HPX / UTM |
|---|---|---|---|---|---|---|
| 0.01 | 31 | 1.446 | 2.743 | 3/31 | 0.000 | 9.39e-03 / 8.88e-03 |

## Typical region against archive volume (gamma=1)

| target | n | median of ratios [95%] | ratio of sums [95%] |
|---|---|---|---|
| 0.01 | 31 | 1.414 [1.189, 1.726] | 2.766 [2.173, 3.277] |

## HEALPix regime (latitude)

- rmse:0.01: Spearman rho=-0.062 (p=0.740, Holm=0.740), belt 1.423 vs cap 1.299 (p=1.000, Holm=1.000)
    given the spectral slope beta: partial rho=-0.193 (p=0.308, n=31); rho(beta, |lat|)=-0.129 (p=0.488); rho(beta, ratio)=-0.646
- budget:0.1: Spearman rho=0.224 (p=0.176, Holm=0.352), belt 100.261 vs cap 126.304 (p=0.068, Holm=0.135)
    given the spectral slope beta: partial rho=0.306 (p=0.066, n=38); rho(beta, |lat|)=-0.051 (p=0.759); rho(beta, ratio)=0.560
- budget:0.05: Spearman rho=0.317 (p=0.050, Holm=0.149), belt 7.173 vs cap 9.829 (p=0.023, Holm=0.093)
    given the spectral slope beta: partial rho=0.422 (p=0.008, n=39); rho(beta, |lat|)=-0.040 (p=0.809); rho(beta, ratio)=0.591
- budget:0.02: Spearman rho=0.334 (p=0.035, Holm=0.140), belt 1.623 vs cap 2.145 (p=0.029, Holm=0.093)
    given the spectral slope beta: partial rho=0.446 (p=0.004, n=40); rho(beta, |lat|)=-0.042 (p=0.795); rho(beta, ratio)=0.590

## Codec ranking (HEALPix side)

- 264 operating points, wins sum to the same number
- jpeg2000_lossy: 151 wins / 264 evaluable, mean rank 1.58
- jpegxl_lossy: 49 wins / 264 evaluable, mean rank 3.05
- sz3: 38 wins / 264 evaluable, mean rank 2.52
- zfp: 16 wins / 242 evaluable, mean rank 4.34
- dwt_zstd: 10 wins / 264 evaluable, mean rank 3.45

## HEALPix representation floor (common reference)

- median 4.038e-03, range [1.340e-04, 1.370e-02] over 40 regions
- every target RMSE below this floor is unreachable on the HEALPix side by construction and must be reported as such.
