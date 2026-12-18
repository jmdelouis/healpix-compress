# Densified settings around the loosest target

40480 encodes on 40 regions, both grids. Ladders: jpeg2000_lossy 195 values of `quality` from 2 to 4000 (factor 1.04); jpegxl_lossy 142 values of `distance` from 0.1 to 25 (factor 1.04); sz3 121 values of `abs_error` from 0.003 to 1 (factor 1.05).

Published settings encoded again: self/hpx 1920 of 1920 files identical, error within 8.7e-13; self/utm 1920 of 1920 files identical, error within 8.5e-13; common_nearest/hpx 1920 of 1920 files identical, error within 6.8e-13; common_nearest/utm 1920 of 1920 files identical, error within 7.8e-13; common_bilinear/hpx 1920 of 1920 files identical, error within 7.5e-13; common_bilinear/utm 1920 of 1920 files identical, error within 7.8e-13.

Ratio HEALPix / native UTM in bytes with no overhead, at the target. "Interpolated" is the estimator of the paper; "encoded" takes on each grid the smallest file within the target. In brackets, 95% intervals by paired resampling. gamma = 1.3.

## Within representation, RMSE 0.003

37 regions (published sweep brackets 37, dense sweep 37).

| Sweep | Estimator | Median | Total bytes | HEALPix smaller | p Wilcoxon | p sign | Median at gamma | Smaller at gamma | p at gamma | Error / target, tile | crop | pair mismatch |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| published | interpolated | 1.226 (1.086-1.466) | 1.407 (1.304-1.489) | 10 of 37 | 0.0033 | 0.0076 | 0.943 | 22 of 37 | 0.19 | | | |
| published | encoded | 1.130 (0.992-1.341) | 1.327 (1.219-1.426) | 13 of 37 | 0.088 | 0.099 | 0.869 | 22 of 37 | 0.036 | 0.918 | 0.861 | 10.8% (max 52.4%) |
| dense | interpolated | 1.210 (1.083-1.435) | 1.356 (1.270-1.424) | 10 of 37 | 0.0048 | 0.0076 | 0.931 | 22 of 37 | 0.07 | | | |
| dense | lower envelope | 1.202 (1.083-1.360) | 1.342 (1.258-1.406) | 10 of 36 | 0.0078 | 0.011 | 0.925 | 22 of 36 | 0.024 | | | |
| dense | encoded | 1.233 (1.087-1.402) | 1.342 (1.260-1.409) | 11 of 37 | 0.0039 | 0.02 | 0.948 | 23 of 37 | 0.057 | 0.987 | 0.984 | 1.2% (max 52.7%) |

Codecs retained on the dense sweep: tile {'jpegxl_lossy': 20, 'jpeg2000_lossy': 17}, crop {'jpeg2000_lossy': 32, 'jpegxl_lossy': 3, 'sz3': 2}.

## Within representation, RMSE 0.01

32 regions (published sweep brackets 32, dense sweep 32).

| Sweep | Estimator | Median | Total bytes | HEALPix smaller | p Wilcoxon | p sign | Median at gamma | Smaller at gamma | p at gamma | Error / target, tile | crop | pair mismatch |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| published | interpolated | 0.933 (0.894-0.992) | 0.952 (0.911-1.007) | 22 of 32 | 0.034 | 0.05 | 0.718 | 30 of 32 | 3.3e-09 | | | |
| published | encoded | 0.987 (0.883-1.025) | 0.938 (0.867-1.012) | 17 of 32 | 0.16 | 0.86 | 0.760 | 32 of 32 | 4.7e-10 | 0.896 | 0.879 | 7.1% (max 30.7%) |
| dense | interpolated | 0.922 (0.882-0.976) | 0.936 (0.894-0.992) | 23 of 32 | 0.024 | 0.02 | 0.709 | 29 of 32 | 1.2e-08 | | | |
| dense | lower envelope | 0.922 (0.882-0.976) | 0.936 (0.894-0.992) | 23 of 32 | 0.024 | 0.02 | 0.709 | 29 of 32 | 1.2e-08 | | | |
| dense | encoded | 0.915 (0.888-0.971) | 0.937 (0.896-0.992) | 23 of 32 | 0.018 | 0.02 | 0.704 | 29 of 32 | 5e-07 | 0.990 | 0.989 | 1.0% (max 42.9%) |

Codecs retained on the dense sweep: tile {'jpeg2000_lossy': 19, 'jpegxl_lossy': 12, 'dwt_zstd': 1}, crop {'jpeg2000_lossy': 22, 'jpegxl_lossy': 10}.

## Against the observation, nearest read, RMSE 0.01

31 regions (published sweep brackets 31, dense sweep 31).

| Sweep | Estimator | Median | Total bytes | HEALPix smaller | p Wilcoxon | p sign | Median at gamma | Smaller at gamma | p at gamma | Error / target, tile | crop | pair mismatch |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| published | interpolated | 1.414 (1.189-1.726) | 2.766 (2.173-3.277) | 2 of 31 | 1.3e-07 | 4.6e-07 | 1.088 | 14 of 31 | 0.11 | | | |
| published | encoded | 1.446 (1.127-1.716) | 2.743 (2.087-3.356) | 3 of 31 | 1.6e-06 | 4.6e-06 | 1.112 | 13 of 31 | 0.09 | 0.939 | 0.888 | 7.1% (max 19.5%) |
| dense | interpolated | 1.368 (1.205-1.706) | 2.616 (2.097-3.053) | 2 of 31 | 1e-07 | 4.6e-07 | 1.052 | 13 of 31 | 0.12 | | | |
| dense | lower envelope | 1.368 (1.205-1.706) | 2.606 (2.095-3.031) | 2 of 31 | 1e-07 | 4.6e-07 | 1.052 | 13 of 31 | 0.12 | | | |
| dense | encoded | 1.354 (1.189-1.849) | 2.579 (2.073-3.003) | 3 of 31 | 4.2e-07 | 4.6e-06 | 1.042 | 13 of 31 | 0.12 | 0.996 | 0.988 | 1.0% (max 46.3%) |

Codecs retained on the dense sweep: tile {'jpeg2000_lossy': 19, 'jpegxl_lossy': 7, 'sz3': 4, 'dwt_zstd': 1}, crop {'jpeg2000_lossy': 20, 'jpegxl_lossy': 10, 'dwt_zstd': 1}.

## Against the observation, interpolating read, RMSE 0.01

32 regions (published sweep brackets 32, dense sweep 32).

| Sweep | Estimator | Median | Total bytes | HEALPix smaller | p Wilcoxon | p sign | Median at gamma | Smaller at gamma | p at gamma | Error / target, tile | crop | pair mismatch |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| published | interpolated | 1.159 (1.113-1.239) | 1.323 (1.243-1.404) | 7 of 32 | 2.3e-05 | 0.0021 | 0.891 | 24 of 32 | 0.0018 | | | |
| published | encoded | 1.075 (1.030-1.276) | 1.306 (1.198-1.398) | 5 of 32 | 0.00018 | 0.00011 | 0.827 | 23 of 32 | 0.0034 | 0.910 | 0.888 | 6.1% (max 21.9%) |
| dense | interpolated | 1.175 (1.118-1.242) | 1.299 (1.225-1.374) | 7 of 32 | 1.6e-05 | 0.0021 | 0.904 | 23 of 32 | 0.0018 | | | |
| dense | lower envelope | 1.175 (1.118-1.242) | 1.299 (1.225-1.374) | 7 of 32 | 1.6e-05 | 0.0021 | 0.904 | 23 of 32 | 0.0018 | | | |
| dense | encoded | 1.179 (1.120-1.233) | 1.290 (1.216-1.365) | 7 of 32 | 3.9e-05 | 0.0021 | 0.907 | 25 of 32 | 0.0032 | 0.992 | 0.988 | 1.2% (max 46.4%) |

Codecs retained on the dense sweep: tile {'jpeg2000_lossy': 21, 'jpegxl_lossy': 10, 'dwt_zstd': 1}, crop {'jpeg2000_lossy': 21, 'jpegxl_lossy': 10, 'dwt_zstd': 1}.

