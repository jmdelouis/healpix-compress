# Level 19 and level 20 under both reads

40 regions, 40 with the three carriers (the direct level-19 carrier is rebuilt from the native window; without it: none).

Mask: 40 regions on the published common mask (72.8 to 81.5 % of the crop); pixels of the mask outside the lattice of centres: 0 at level 20, 0 at level 19.

## Published rows encoded again

| sweep | rows | unmatched | files identical | largest relative difference of an error |
|---|---|---|---|---|
| l20/nearest | 2720 | 0 | 2720 | 8.7e-13 |
| l20/bilinear | 2720 | 0 | 2720 | 7.5e-13 |
| l19_direct/nearest | 2720 | 0 | 2720 | 3.0e-07 |
| l19_aggregate/nearest | 2720 | 0 | 2720 | 0.0e+00 |

Floors against level19_direct.csv: floor/l20/nearest on 40 regions within 0.0e+00; floor/l19_direct/nearest on 40 regions within 7.3e-13; floor/l19_aggregate/nearest on 40 regions within 0.0e+00.

Published digest (level19_rd.json), [here, published]:

- l19_aggregate: rmse_0.01 reached_l19 [20, 20], reached_l20 [31, 31], n [16, 16], median [1.2354880526573697, 1.2354880526573764]; budget_0.02 n [39, 39], median [1.593861130443151, 1.5938611304431725]; budget_0.05 n [39, 39], median [1.9943615143109037, 1.994361514310909]; budget_0.1 n [16, 16], median [2.225726279168339, 2.2257262791683425]
- l19_direct: rmse_0.01 reached_l19 [19, 19], reached_l20 [31, 31], n [16, 16], median [1.3007234011398083, 1.3007234011398046]; budget_0.02 n [39, 39], median [1.5917871038781033, 1.5917871038781233]; budget_0.05 n [39, 39], median [2.0004122292536053, 2.0004122292536017]; budget_0.1 n [16, 16], median [2.229161398980153, 2.2291613989801604]

## Error without coding (40 regions)

| chain | median floor | over level 20, same read | range |
|---|---|---|---|
| l20/nearest | 0.00404 | 1 |  |
| l20/bilinear | 0.00199 | 1 |  |
| l19_direct/nearest | 0.00859 | 2.253 | 2.115 to 2.498 |
| l19_direct/bilinear | 0.00536 | 2.720 | 2.224 to 2.909 |
| l19_aggregate/nearest | 0.00856 | 2.243 | 2.057 to 2.475 |
| l19_aggregate/bilinear | 0.00598 | 3.073 | 2.321 to 3.414 |

| carrier | bilinear over nearest | squared error removed |
|---|---|---|
| l20 | 0.584 (0.317 to 0.921) | 66 % |
| l19_direct | 0.703 (0.435 to 0.912) | 51 % |
| l19_aggregate | 0.795 (0.511 to 0.983) | 37 % |

l19_direct read bilinearly over level 20 read by the nearest cell: 1.579 (0.922 to 2.278), above one on 39 of 40.

l19_aggregate read bilinearly over level 20 read by the nearest cell: 1.784 (1.083 to 2.428), above one on 40 of 40.

## Target RMSE 0.003 (three carriers, 40 regions)

Native crop reaches it on 39.

| chain | reached | both with native | size over native | interval | p |
|---|---|---|---|---|---|
| l20/nearest | 12 | 12 | 1.345 | 1.174 to 2.049 | 0.0122 |
| l20/bilinear | 23 | 23 | 1.407 | 1.226 to 1.829 | 0.000253 |
| l19_direct/nearest | 7 | 7 | 1.420 | 0.719 to 1.724 | 0.219 |
| l19_direct/bilinear | 11 | 11 | 1.191 | 1.065 to 1.576 | 0.147 |
| l19_aggregate/nearest | 7 | 7 | 1.008 | 0.725 to 1.590 | 0.375 |
| l19_aggregate/bilinear | 8 | 8 | 1.109 | 0.721 to 1.487 | 0.547 |

| level 19 over level 20 | reached | both | size ratio | range | p |
|---|---|---|---|---|---|
| l19_aggregate/nearest over l20/nearest | 7 / 12 | 5 | 1.242 | 0.843 to 2.153 | 0.125 |
| l19_aggregate/bilinear over l20/bilinear | 8 / 23 | 7 | 1.141 | 1.011 to 1.546 | 0.0156 |
| l19_aggregate/bilinear over l20/nearest | 8 / 12 | 7 | 0.970 | 0.774 to 1.173 | 0.938 |
| l19_direct/nearest over l20/nearest | 7 / 12 | 5 | 1.280 | 1.254 to 2.312 | 0.0625 |
| l19_direct/bilinear over l20/bilinear | 11 / 23 | 9 | 1.161 | 1.003 to 2.139 | 0.00391 |
| l19_direct/bilinear over l20/nearest | 11 / 12 | 9 | 0.941 | 0.876 to 1.286 | 0.57 |

## Target RMSE 0.01 (three carriers, 40 regions)

Native crop reaches it on 35.

| chain | reached | both with native | size over native | interval | p |
|---|---|---|---|---|---|
| l20/nearest | 31 | 31 | 1.414 | 1.189 to 1.726 | <1e-4 |
| l20/bilinear | 32 | 32 | 1.159 | 1.113 to 1.239 | <1e-4 |
| l19_direct/nearest | 19 | 19 | 1.383 | 0.985 to 1.882 | 0.0955 |
| l19_direct/bilinear | 23 | 23 | 1.072 | 0.972 to 1.156 | 0.393 |
| l19_aggregate/nearest | 20 | 19 | 1.321 | 0.990 to 1.768 | 0.113 |
| l19_aggregate/bilinear | 23 | 22 | 1.074 | 0.968 to 1.203 | 0.29 |

| level 19 over level 20 | reached | both | size ratio | range | p |
|---|---|---|---|---|---|
| l19_aggregate/nearest over l20/nearest | 20 / 31 | 16 | 1.235 | 0.477 to 2.119 | 0.0507 |
| l19_aggregate/bilinear over l20/bilinear | 23 / 32 | 19 | 1.053 | 0.476 to 1.529 | 0.0728 |
| l19_aggregate/bilinear over l20/nearest | 23 / 31 | 19 | 0.964 | 0.476 to 1.270 | 0.0602 |
| l19_direct/nearest over l20/nearest | 19 / 31 | 16 | 1.301 | 0.477 to 2.202 | 0.025 |
| l19_direct/bilinear over l20/bilinear | 23 / 32 | 20 | 1.025 | 0.476 to 1.454 | 0.0973 |
| l19_direct/bilinear over l20/nearest | 23 / 31 | 20 | 0.929 | 0.476 to 1.035 | <1e-4 |

## Budget 2 % of the raw tile (three carriers, 40 regions)

| chain | n | error over native | range |
|---|---|---|---|
| l20/nearest | 40 | 1.958 | 1.319 to 95.808 |
| l20/bilinear | 40 | 1.469 | 1.172 to 60.064 |
| l19_direct/nearest | 39 | 3.159 | 1.606 to 21.300 |
| l19_direct/bilinear | 39 | 2.145 | 1.449 to 15.974 |
| l19_aggregate/nearest | 39 | 3.147 | 1.585 to 20.629 |
| l19_aggregate/bilinear | 39 | 2.397 | 1.530 to 17.489 |

| level 19 over level 20 | n | error ratio | range | p |
|---|---|---|---|---|
| l19_aggregate/nearest over l20/nearest | 39 | 1.594 | 1.202 to 2.134 | <1e-4 |
| l19_aggregate/bilinear over l20/bilinear | 39 | 1.618 | 1.248 to 2.736 | <1e-4 |
| l19_aggregate/bilinear over l20/nearest | 39 | 1.224 | 0.913 to 1.809 | <1e-4 |
| l19_direct/nearest over l20/nearest | 39 | 1.592 | 1.218 to 2.204 | <1e-4 |
| l19_direct/bilinear over l20/bilinear | 39 | 1.465 | 1.187 to 2.499 | <1e-4 |
| l19_direct/bilinear over l20/nearest | 39 | 1.125 | 0.793 to 1.653 | <1e-4 |

## Budget 5 % of the raw tile (three carriers, 40 regions)

| chain | n | error over native | range |
|---|---|---|---|
| l20/nearest | 39 | 8.197 | 4.689 to 47.440 |
| l20/bilinear | 39 | 5.118 | 3.629 to 31.086 |
| l19_direct/nearest | 39 | 16.398 | 8.529 to 105.884 |
| l19_direct/bilinear | 39 | 11.248 | 7.099 to 79.410 |
| l19_aggregate/nearest | 39 | 16.386 | 8.505 to 102.560 |
| l19_aggregate/bilinear | 39 | 12.734 | 7.731 to 86.949 |

| level 19 over level 20 | n | error ratio | range | p |
|---|---|---|---|---|
| l19_aggregate/nearest over l20/nearest | 39 | 1.994 | 1.692 to 2.238 | <1e-4 |
| l19_aggregate/bilinear over l20/bilinear | 39 | 2.515 | 1.879 to 3.103 | <1e-4 |
| l19_aggregate/bilinear over l20/nearest | 39 | 1.585 | 1.028 to 1.833 | <1e-4 |
| l19_direct/nearest over l20/nearest | 39 | 2.000 | 1.792 to 2.245 | <1e-4 |
| l19_direct/bilinear over l20/bilinear | 39 | 2.243 | 1.801 to 2.730 | <1e-4 |
| l19_direct/bilinear over l20/nearest | 39 | 1.443 | 0.876 to 1.674 | <1e-4 |

## Budget 10 % of the raw tile (three carriers, 40 regions)

| chain | n | error over native | range |
|---|---|---|---|
| l20/nearest | 38 | 104.024 | 56.324 to 427.107 |
| l20/bilinear | 38 | 60.985 | 42.249 to 279.507 |
| l19_direct/nearest | 16 | 206.044 | 131.090 to 465.637 |
| l19_direct/bilinear | 21 | 144.750 | 109.110 to 585.707 |
| l19_aggregate/nearest | 16 | 219.623 | 132.700 to 499.652 |
| l19_aggregate/bilinear | 16 | 169.515 | 118.839 to 592.363 |

| level 19 over level 20 | n | error ratio | range | p |
|---|---|---|---|---|
| l19_aggregate/nearest over l20/nearest | 16 | 2.226 | 2.046 to 2.364 | <1e-4 |
| l19_aggregate/bilinear over l20/bilinear | 16 | 3.010 | 2.289 to 3.331 | <1e-4 |
| l19_aggregate/bilinear over l20/nearest | 16 | 1.776 | 1.077 to 2.308 | <1e-4 |
| l19_direct/nearest over l20/nearest | 16 | 2.229 | 2.107 to 2.327 | <1e-4 |
| l19_direct/bilinear over l20/bilinear | 21 | 2.653 | 2.170 to 2.838 | <1e-4 |
| l19_direct/bilinear over l20/nearest | 21 | 1.572 | 0.918 to 2.165 | <1e-4 |
