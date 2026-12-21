# PSF chain at RMSE 0.01: total bytes by codec choice

Shared regions: 30 of 40 (codecs read on them: zfp, sz3, jpeg2000_lossy, dwt_zstd)

| codec | n | total | 95% CI | threshold | total / gamma |
|---|---|---|---|---|---|
| free choice (Table X regions) | 32 | 1.035 | 1.003-1.071 | 3.5% | 0.796 |
| free choice (shared regions) | 30 | 1.035 | 1.003-1.072 | 3.5% | 0.796 |
| zfp (shared regions) | 30 | 1.856 | 1.788-1.936 | 85.6% | 1.427 |
| sz3 (shared regions) | 30 | 1.477 | 1.410-1.555 | 47.7% | 1.136 |
| jpeg2000_lossy (shared regions) | 30 | 1.189 | 1.150-1.220 | 18.9% | 0.914 |
| dwt_zstd (shared regions) | 30 | 1.133 | 1.101-1.171 | 13.3% | 0.872 |
| jpegxl_lossy (own regions, below coverage) | 27 | 0.996 | 0.964-1.029 | -0.4% | 0.766 |

Leave one region out (32 regions): threshold 2.54% to 4.15%
Leave one class out: agriculture 4.06%, forest 2.97%, urban 3.96%, water 3.20%
Urban share of the native bytes: 56.8%
