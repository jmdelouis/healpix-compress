# The synthetic recovery control over seeds, slope, noise and damping

40 regions, 3 realisations (seeds 23, 101, 202), slope offsets -0.5, +0, +0.5, noise scales 0, 0.5, 1, 2, dampings 0.001, 0.01, 0.1; 640 rows. The realisations are measured on every region at the published damping; the slope, the noise and the damping on 8 regions: agriculture__beauce, agriculture__canterbury, forest__amazon, forest__appalachian, urban__cape_town, urban__mexico_city, water__caspian_sea, water__great_salt_lake.

Recovery is 1 - e/blur, with e the error of the PSF-aware tile against the latent field and blur the error of the observed field against it, per region and realisation.

## The published point, measured again

- resampling_error.csv, clough_tocher: 40 of 40 regions, error within 2.3e-13, blur within 6.6e-15, slope identical True, width identical True
- resampling_error.csv, psf: 40 of 40 regions, error within 1.2e-06, blur within 6.6e-15, slope identical True, width identical True
- resampling_error_noise0.csv, clough_tocher: 40 of 40 regions, error within 2.0e-13, blur within 6.6e-15, slope identical True, width identical True
- resampling_error_noise0.csv, psf: 40 of 40 regions, error within 1.2e-06, blur within 6.6e-15, slope identical True, width identical True

## Realisations, without noise

| damping | regions recovering, per seed | range | median recovery, per seed | positive on every seed | on none | mixed | spread over seeds (median, max) |
|---|---|---|---|---|---|---|---|
| 0.001 | 31, 29, 31 | 29 to 31 | +13.8 %, +9.9 %, +14.0 % | 29 | 9 | 2 | 3.9, 5.7 points |

| damping | class | median recovery, range over seeds |
|---|---|---|
| 0.001 | agriculture | +10.0 % to +14.0 % |
| 0.001 | forest | -6.4 % to -3.5 % |
| 0.001 | urban | +12.1 % to +15.9 % |
| 0.001 | water | +10.3 % to +14.1 % |

## Realisations, at the measured noise

| damping | regions recovering, per seed | range | median recovery, per seed | positive on every seed | on none | mixed | spread over seeds (median, max) |
|---|---|---|---|---|---|---|---|
| 0.001 | 18, 15, 18 | 15 to 18 | -2.5 %, -4.9 %, -2.2 % | 15 | 22 | 3 | 2.4, 30.1 points |

| damping | class | median recovery, range over seeds |
|---|---|---|
| 0.001 | agriculture | -4.9 % to -2.2 % |
| 0.001 | forest | -55.4 % to -54.0 % |
| 0.001 | urban | +2.8 % to +4.6 % |
| 0.001 | water | -14.6 % to -12.8 % |

## Slope, without noise (seed 23)

| damping | slope offset | regions recovering | median recovery | by class |
|---|---|---|---|---|
| 0.001 | -0.5 | 6 of 8 | +11.3 % | agriculture +11.9 %, forest +0.9 %, urban +14.3 %, water +6.6 % |
| 0.001 | +0 | 7 of 8 | +13.3 % | agriculture +13.7 %, forest +2.5 %, urban +16.4 %, water +8.4 % |
| 0.001 | +0.5 | 7 of 8 | +14.0 % | agriculture +14.0 %, forest +4.2 %, urban +18.3 %, water +10.2 % |

## Slope, at the measured noise (seed 23)

| damping | slope offset | regions recovering | median recovery | by class |
|---|---|---|---|---|
| 0.001 | -0.5 | 6 of 8 | +6.8 % | agriculture +7.7 %, forest -7.4 %, urban +10.3 %, water +4.1 % |
| 0.001 | +0 | 3 of 8 | -4.6 % | agriculture -8.3 %, forest -17.8 %, urban +6.0 %, water +0.9 % |
| 0.001 | +0.5 | 0 of 8 | -45.4 % | agriculture -105.5 %, forest -64.5 %, urban -19.5 %, water -24.8 % |

## Noise (seed 23, fitted slope)

| damping | noise scale | regions recovering | median recovery | by class |
|---|---|---|---|---|
| 0.001 | 0 | 7 of 8 | +13.3 % | agriculture +13.7 %, forest +2.5 %, urban +16.4 %, water +8.4 % |
| 0.001 | 0.5 | 6 of 8 | +7.6 % | agriculture +7.6 %, forest -2.9 %, urban +13.6 %, water +6.5 % |
| 0.001 | 1 | 3 of 8 | -4.6 % | agriculture -8.3 %, forest -17.8 %, urban +6.0 %, water +0.9 % |
| 0.001 | 2 | 0 of 8 | -29.4 % | agriculture -55.7 %, forest -64.3 %, urban -19.8 %, water -18.9 % |
| 0.01 | 0 | 7 of 8 | +14.4 % | agriculture +17.4 %, forest +3.8 %, urban +17.1 %, water +9.8 % |
| 0.01 | 0.5 | 7 of 8 | +11.8 % | agriculture +11.8 %, forest -1.3 %, urban +15.0 %, water +8.1 % |
| 0.01 | 1 | 4 of 8 | -1.8 % | agriculture -3.0 %, forest -15.4 %, urban +9.2 %, water +3.3 % |
| 0.01 | 2 | 0 of 8 | -25.3 % | agriculture -46.9 %, forest -59.8 %, urban -11.1 %, water -13.8 % |
| 0.1 | 0 | 7 of 8 | +9.6 % | agriculture +14.3 %, forest +2.1 %, urban +10.8 %, water +6.3 % |
| 0.1 | 0.5 | 7 of 8 | +8.3 % | agriculture +11.3 %, forest -1.3 %, urban +9.9 %, water +5.4 % |
| 0.1 | 1 | 5 of 8 | +2.9 % | agriculture +2.9 %, forest -10.9 %, urban +7.4 %, water +2.7 % |
| 0.1 | 2 | 1 of 8 | -15.4 % | agriculture -24.7 %, forest -43.0 %, urban -2.1 %, water -7.3 % |

## The damping that recovers most, per region

| noise scale | best at 0.001 | best at 0.01 | best at 0.1 | regions recovering at their best damping | median |
|---|---|---|---|---|---|
| 0 | 1 | 7 | 0 | 7 | +14.5 % |
| 0.5 | 0 | 5 | 3 | 7 | +11.9 % |
| 1 | 0 | 3 | 5 | 5 | +2.9 % |
| 2 | 0 | 0 | 8 | 1 | -15.4 % |

## Against the latent field, PSF-aware tile over Clough--Tocher

| noise | damping | pairs | PSF closer | median error ratio | regions where PSF is closer in median |
|---|---|---|---|---|---|
| 0 | 0.001 | 120 | 117 | 0.794 | 39 of 40 |
| 0 | 0.01 | 8 | 8 | 0.772 | 8 of 8 |
| 0 | 0.1 | 8 | 8 | 0.803 | 8 of 8 |
| 1 | 0.001 | 120 | 87 | 0.912 | 29 of 40 |
| 1 | 0.01 | 8 | 8 | 0.865 | 8 of 8 |
| 1 | 0.1 | 8 | 8 | 0.852 | 8 of 8 |

## Clough--Tocher against the observed field

- noise_0: median error by seed 1.893e-03, 2.043e-03, 2.042e-03; share of the field's standard deviation, class medians over seeds: agriculture 5.7 to 6.6 %, forest 3.9 to 4.5 %, urban 10.3 to 11.6 %, water 6.7 to 7.6 %
- noise_1: median error by seed 2.795e-03, 2.904e-03, 2.898e-03; share of the field's standard deviation, class medians over seeds: agriculture 7.5 to 8.3 %, forest 8.0 to 8.9 %, urban 14.8 to 15.7 %, water 9.4 to 10.3 %
