# The PSF-aware tile read through its own forward operator

40 regions. Every chain is scored against the observation on the eroded intersection mask of the published sweeps.

## Is it the published PSF sweep, read differently?

- rows 2720, unmatched 0, files of the same size 2720, error against the tile within 0.0e+00
- regions on the mask of the native side: 40
- operator: 40 regions, mode ['psf'], FWHM 12.50 m, constant field read as 1.0000 to 1.0000
- floors of the 4 regions of psf_matched_floor.json reproduced within 2.2e-02

## Error without coding

| chain | median | range | share of the scene's std |
|---|---|---|---|
| psf/operator | 1.908e-05 | 1.76e-06 to 1.53e-03 | 0.06 % |
| ct/bilinear | 1.988e-03 | 1.21e-04 to 6.74e-03 | 5.91 % |
| ct/nearest | 4.038e-03 | 1.34e-04 to 1.37e-02 | 10.12 % |

psf/operator over ct/bilinear: median 0.0104 (0.0070 to 0.3032).

psf/operator over ct/nearest: median 0.0058 (0.0028 to 0.2048).

## Coding error passed on by the operator

Over 2217 settings of 40 regions, the error coding adds on the native pixels is 0.59 of the tile's own coding error in median (0.46 to 0.72 per region); 0.38 on the settings whose tile error is at most 1e-3. By codec: zfp 0.50, sz3 0.66, jpeg2000_lossy 0.64, jpegxl_lossy 0.51, dwt_zstd 0.64.

## Target RMSE 0.0001

reached: psf/operator 39, ct/bilinear 0, ct/nearest 0, native 40

| size ratio | both | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 39 | 1.904 | 1.833 to 1.971 | 0.892 to 2.371 | <1e-4 | yes |
| psf/operator over ct/bilinear | 0 | -- | -- to -- | -- to -- | -- | no |
| ct/bilinear over native | 0 | -- | -- to -- | -- to -- | -- | no |

## Target RMSE 0.0003

reached: psf/operator 39, ct/bilinear 3, ct/nearest 2, native 40

| size ratio | both | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 39 | 1.656 | 1.571 to 1.715 | 0.771 to 1.934 | <1e-4 | yes |
| psf/operator over ct/bilinear | 3 | 0.699 | 0.500 to 0.743 | 0.500 to 0.743 | -- | no |
| ct/bilinear over native | 3 | 1.936 | 1.643 to 2.429 | 1.643 to 2.429 | -- | no |

## Target RMSE 0.001

reached: psf/operator 38, ct/bilinear 10, ct/nearest 7, native 40

| size ratio | both | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 38 | 1.391 | 1.304 to 1.502 | 0.560 to 2.233 | <1e-4 | yes |
| psf/operator over ct/bilinear | 10 | 0.743 | 0.530 to 0.999 | 0.475 to 1.290 | 0.0273 | no |
| ct/bilinear over native | 10 | 1.622 | 1.076 to 2.365 | 0.771 to 2.532 | 0.0195 | no |

## Target RMSE 0.003

reached: psf/operator 37, ct/bilinear 23, ct/nearest 12, native 39

| size ratio | both | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 37 | 1.182 | 1.109 to 1.279 | 0.500 to 1.468 | <1e-4 | yes |
| psf/operator over ct/bilinear | 23 | 0.693 | 0.646 to 0.867 | 0.306 to 1.050 | <1e-4 | no |
| ct/bilinear over native | 23 | 1.407 | 1.226 to 1.829 | 0.476 to 4.360 | 0.000253 | no |

## Target RMSE 0.01

reached: psf/operator 32, ct/bilinear 32, ct/nearest 31, native 35

| size ratio | both | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 32 | 1.051 | 0.994 to 1.112 | 0.816 to 1.333 | 0.0309 | yes |
| psf/operator over ct/bilinear | 32 | 0.951 | 0.805 to 1.001 | 0.639 to 1.150 | 0.00144 | yes |
| ct/bilinear over native | 32 | 1.159 | 1.113 to 1.239 | 0.813 to 1.901 | <1e-4 | yes |

## Budget 2 % of the raw tile

| error ratio | n | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 40 | 1.147 | 1.085 to 1.205 | 0.970 to 2.377 | <1e-4 | yes |
| psf/operator over ct/bilinear | 40 | 0.773 | 0.759 to 0.791 | 0.040 to 0.883 | <1e-4 | yes |
| ct/bilinear over native | 40 | 1.469 | 1.329 to 1.589 | 1.172 to 60.064 | <1e-4 | yes |

## Budget 5 % of the raw tile

| error ratio | n | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 39 | 2.302 | 2.219 to 2.362 | 1.884 to 3.316 | <1e-4 | yes |
| psf/operator over ct/bilinear | 39 | 0.428 | 0.403 to 0.470 | 0.073 to 0.688 | <1e-4 | yes |
| ct/bilinear over native | 39 | 5.118 | 4.705 to 5.482 | 3.629 to 31.086 | <1e-4 | yes |

## Budget 10 % of the raw tile

| error ratio | n | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 38 | 8.586 | 8.276 to 9.138 | 6.459 to 17.132 | <1e-4 | yes |
| psf/operator over ct/bilinear | 39 | 0.146 | 0.138 to 0.166 | 0.023 to 0.347 | <1e-4 | yes |
| ct/bilinear over native | 38 | 60.985 | 54.548 to 71.740 | 42.249 to 279.507 | <1e-4 | yes |

## Budget 20 % of the raw tile

| error ratio | n | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 7 | 143.444 | 132.244 to 154.277 | 122.098 to 1737.363 | 0.0156 | no |
| psf/operator over ct/bilinear | 37 | 0.024 | 0.023 to 0.027 | 0.010 to 0.305 | <1e-4 | yes |
| ct/bilinear over native | 7 | 5691.291 | 4864.277 to 6977.651 | 4807.109 to 7426.312 | 0.0156 | no |

## Budget 40 % of the raw tile

| error ratio | n | median | interval | range | p | reportable |
|---|---|---|---|---|---|---|
| psf/operator over native | 0 | -- | -- to -- | -- to -- | -- | no |
| psf/operator over ct/bilinear | 12 | 0.011 | 0.010 to 0.011 | 0.008 to 0.018 | 0.000488 | no |
| ct/bilinear over native | 0 | -- | -- to -- | -- to -- | -- | no |

## Under the rules of the paper (update_paper_numbers.py, overhead 1.3)

| target | n | bracketed | reported | median | p Holm | with no overhead | interval |
|---|---|---|---|---|---|---|---|
| rmse 0.0001 | 39 | 98 % | yes | 1.465 | <1e-4 | 1.904 | 1.833 to 1.971 |
| rmse 0.0003 | 39 | 98 % | yes | 1.274 | <1e-4 | 1.656 | 1.571 to 1.715 |
| rmse 0.001 | 38 | 95 % | yes | 1.070 | 0.0357 | 1.391 | 1.304 to 1.502 |
| rmse 0.003 | 37 | 92 % | yes | 0.909 | 0.000242 | 1.182 | 1.109 to 1.279 |
| rmse 0.01 | 32 | 80 % | yes | 0.809 | <1e-4 | 1.051 | 0.994 to 1.112 |
| budget 0.4 | 0 | 0 % | no | -- | -- | -- | -- to -- |
| budget 0.2 | 24 | 60 % | no | 14.374 | -- | 48.848 | 40.824 to 54.814 |
| budget 0.1 | 38 | 95 % | yes | 2.727 | <1e-4 | 8.586 | 8.276 to 9.138 |
| budget 0.05 | 39 | 98 % | yes | 1.115 | <1e-4 | 2.302 | 2.219 to 2.362 |
| budget 0.02 | 40 | 100 % | yes | 0.874 | <1e-4 | 1.147 | 1.085 to 1.205 |
