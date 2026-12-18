# How to reproduce the analysis

The offline run starts from the numerical inputs in [original_data](original_data/README.md) and [data](data/). No login, telescope software or internet connection is needed once the Python packages are available. The separate [archive checks](#check-the-original-files) read the larger source files.

## Run from a clean copy

Use Python 3.12. The reference calculations used Python 3.12.2 and the versions in [requirements.txt](requirements.txt). Run the following commands in the repository directory. The activation line is for macOS and Linux. In Windows PowerShell use `.venv\Scripts\Activate.ps1` instead.

```sh
python3 -m venv .venv
. .venv/bin/activate
python run.py --verify
python -m pip install -r requirements.txt
python run.py --check --full --figures
```

| Command | What it does |
|---|---|
| `python run.py --verify` | Checks every file listed in [SHA256SUMS](SHA256SUMS) using the Python standard library. |
| `python run.py --check` | Verifies the files, calculates the main tables and compares them with [results](results/). |
| `python run.py --full --check` | Also varies flare timing and receiver settings, retains all 290,880 filter cases, tests the frequency offset on other dates, simulates noise and repeats the fine search in the lower receiver window. |
| `python run.py --check --full --figures` | Also makes the 11 figures as PDF and PNG files. |
| `python run.py --figures` | Recalculates and draws the main results without comparing them with the reference files. Use this after deliberately changing inputs or code. |

[The driver](run.py) writes to `build/`. The reference files stay in `results/` and `figures/`. A shorter run leaves any additional files from an earlier full run in place. Use a clean directory for a comparison. Keep Python assertions enabled. Astropy uses the Earth orientation table supplied by the pinned `astropy-iers-data` package. The code sets numerical libraries to one thread.

[The checks](analysis/checks.py) verify the printed sequence, sample counts, overlapping sky selections, velocities and control results. They compare labels and numbers in the reference tables. For numeric differences the relative tolerance is 2 × 10⁻⁹ and the absolute tolerance is 2 × 10⁻⁶ in the reported units. Different numerical libraries can change the last digits of a fit. Read the first reported difference before interpreting any later outputs.

The [plotting code](analysis/charts.py) reads the newly calculated tables. The supplied PDFs contain live text and vector graphics. The PNG previews are at 600 dpi. The supplied figures use Myriad Pro. The default rebuild uses Matplotlib's DejaVu Sans and adjusts the page size to fit the labels. To use your own licensed Myriad Pro files, set `WOW_FONT_DIR` to a directory with the four OpenType faces named in [fonts.py](analysis/fonts.py). Font files are not distributed. Figure files can differ across fonts and platforms.

## Find a calculation

All generated file names below are relative to `build/`. Text tables use tabs, a header and a decimal point. Read identifiers with leading zeros as strings. NumPy archives can be opened with `numpy.load(path, allow_pickle=False)`. Blank entries in tables indicate unavailable values, inapplicable tests or infeasible fits.

| Question | Code | Main output |
|---|---|---|
| What did the paper record? | [Printout](analysis/printout.py), [event](analysis/event.py) | `event_windows.tsv`, optional `print_comparison.tsv` |
| Which frequency fits the sky? | [Calibration](analysis/calibration.py), [maps](analysis/maps.py), [offsets](analysis/offsets.py) | `frequency_scores.tsv`, `frequency_ranks.tsv`, `offset_average.tsv`, `offset_predictions.tsv` |
| How does the pattern move? | [Motion](analysis/motion.py), [other dates](analysis/seasons.py) | `motion_pairs.tsv`, `motion_pooled.tsv`, `january.tsv`, `season_best.tsv` |
| Should there have been a second pass? | [Pulse fits](analysis/event.py), [OY372](analysis/calibrator.py), [receiver](analysis/receiver.py), [filters](analysis/passband.py), [noise](analysis/conditional.py) | `pulse_models.tsv`, `flare_phase.tsv`, `calibrator_predictions.tsv`, `responses.tsv`, `passband.tsv`, `conditioned.tsv` |
| Did a signal recur? | [Other dates](analysis/returns.py), [background](analysis/background.py) | `weak_overlap.tsv`, `return_timing.tsv`, `multi_date_drift.tsv`, `run_pair_stats.tsv`, `fixed_tracks.tsv` |
| Could a satellite cross at this speed? | [Geometry](analysis/geometry.py), [propagation](analysis/elements.py) | `orbit_constructions.tsv`, `orbit_patterns.tsv`, `coverage.tsv`, `sky_objects.tsv` |
| Could the signal come from hydrogen? | [Physical estimates](analysis/physics.py), [thermal width](analysis/stars.py), [spectra](analysis/green_bank.py) | `inversion.tsv`, `burst_example.tsv`, `thermal.tsv`, `gas_summary.tsv`, `gbt_gas_line.tsv` |
| Which stars and observing positions are in the regions? | [Gaia and footprint](analysis/stars.py) | `gaia_comparison.tsv`, `gaia_placements.tsv`, `star_counts.tsv`, `area.tsv`, `pointings.tsv` |
| What appeared at Green Bank? | [Velocities](analysis/coordinates.py), [searches](analysis/green_bank_search.py), [line](analysis/green_bank.py) | `velocities.tsv`, `gbt_screening.tsv`, `gbt_line_peaks.tsv`, `gbt_cross_prediction.tsv`, `gbt_pair_summary.tsv` |

## Reading and timing

The [event table](original_data/event.tsv) stores zero based rows and channels 1 through 50. A dot is a blank. The six values in channel 2 at rows 57 to 62 are 6, 14, 26, 30, 19 and 5. The model fits the midpoints of the six intervals, adding 0.5 to each lower edge. In the wider scan comparison a printed 0 counts as a mark. The [marked cells](original_data/marked_cells.tsv) record manual decisions on the event page.

The end of the U exposure is the clock reference. The midpoint is five seconds earlier. For the fit, row `i` has midpoint `(i − 60) × 12 / 1.00273790935` seconds relative to the U midpoint. The separation is `172.37 / 1.00273790935` seconds. The comparison windows are rows 43 to 48 and 71 to 76. A negative order denotes a missed earlier pass. A positive order denotes a missed later pass. All dates use EST on the Ohio clock, five hours behind UTC.

## Assigning frequencies

At printed second oscillator setting `L` in kHz and channel `n`, I tested

```text
f_kHz = 1420405.6 + a (L - R) + 10 b (n - 25.5)
a, b = -1 or +1
R = 119900, 120000 or 120100 kHz
```

At U, `L = 120185` and `n = 2`. The settings `(−1, +1, 120000)` and `(+1, −1, 120100)` give 1419.9856 and 1420.7256 MHz respectively. The latter follows [Méndez et al., Eq. 5](https://arxiv.org/html/2508.10657v1). Values quoted to a fraction of a kHz refer to the calculation. A single 10 kHz channel does not measure a carrier to that precision.

The [Dixon diagram](https://articles.adsabs.harvard.edu/pdf/1985IAUS..112..305D#page=2) labels the first oscillator at 1390 MHz. [Ehman's reproduction](https://www.bigear.org/Wow30th/Doc182-02al.jpg) shows the same diagram. [His text](https://www.bigear.org/Wow30th/wow30th.htm) gives 1450.5056 MHz. For a 149.765 MHz intermediate filter, the lower channel center is consistent with `1390.4056 + 149.765 − 120.185` MHz. The diagram does not establish the last four digits, the filter order or the setting on this date.

### Sky comparison

I used 17 runs in the wider field and 13 near Wow! [The row list](data/scans.tsv) fixes the selected pages, times, declination steps and oscillator values. The first 12 rows of each run initialize the model and are omitted from scoring. I kept channels 1 to 50 in the wide field and excluded channel 2 in every nearby comparison.

[Coordinates](analysis/coordinates.py) are anchored to the two J2000 positions and the fitted transit. A change in observing time moves the pointing and changes the projected observer velocity. I used the radio definition of velocity, a rest frequency of 1420.405751768 MHz and a solar motion of 20 km/s toward right ascension 18h, declination +30° in B1900. For a projected correction `v` the predicted velocity is `c [1 − f / (f_rest (1 + v/c))]`.

HI4PI was broadened from 16.2 to 40 arcmin across the scan and integrated over a 10 kHz channel. LAB used the 10 km/s maps at bin midpoints, linear interpolation and a broadening from 36 to 40 arcmin. Both maps already have coarser resolution along the scan than the approximately 8 arcmin beam. The model cannot recover structure smaller than each survey's beam.

For each channel I calculated the predicted difference `D` between the beams. The direct model uses its magnitude. For a baseline `B` initialized to the first difference I used

```text
B[t] = (1 - w) B[t-1] + w D[t]
prediction[t] = abs(D[t] - B[t])
```

The slow model uses `w = 1/50` and the fast model `1/6`. These are simplified descriptions of the response to the sky. The separate bright signal tests below also update the noise estimate.

I capped printed codes at 3 and repeated the comparison with just blank or marked cells. For each matrix I subtracted row and channel means and added back the overall mean. The score `r` is the dot product of the two resulting matrices divided by their norms. I weighted runs by the number of scored rows, then averaged dates equally. The `other` column in [frequency_ranks.tsv](results/frequency_ranks.tsv) gives the highest score of the ten choices remaining after both named conversions are excluded.

The printed event page contributes 76 rows after removal of the six high readings. The closest intervals are rows 45 to 56 and 63 to 74. They are centered together in `flanks` and separately in `separate`. On the other dates the intervals extend from 180 to 36 seconds before and 36 to 180 seconds after transit. Each side needs at least ten usable rows.

The [pointing checks](data/pointing_tests.tsv) keep the printed readings and oscillator settings fixed and shift the predicted beam positions and velocities by −24, 0 or +24 seconds. The offline run checks the central time and summarizes the other two calculations. The map command below recalculates all three.

### Offset and motion checks

In the free offset test, replace `a (L − R)` by `a (L − 120000) + α`. I varied the band center offset in steps of 5 kHz over a common range for each field. The pivots for Fig. 2 are 120.000 and 120.180 MHz. The additional test in `--full` uses channels 8 to 43 and a finer grid near zero. I selected the offset on 13 to 17 August in the wider field and evaluated the remaining dates without fitting it again.

The [comparison between dates](analysis/motion.py) interpolates pairs of printed patterns to common right ascensions at the same declination. It estimates the shift in channels by Fourier cross correlation with zero padding and tests the effect of tapering the band edges. The predicted shift is `(Δf − a ΔL) / (10 b)` with both differences in kHz. A constant offset cancels. Pairs that share a date are correlated.

For the later checks I searched reference frequencies at 4 kHz intervals for each sign combination. September, December and February use binary marks. I tested three February pointing choices. `clock` locates the scan by time, `unchanged` keeps the printed right ascension and `printed` applies the five minute correction used in August. The January comparison uses the sightline and readings in [Figs. 5 and 6 of the Arecibo preprint](https://arxiv.org/html/2508.10657v1).

## Pulse shape and receiver

I integrated the product of the beam and source intensity over each ten second exposure by 32 point Gaussian quadrature. The Gaussian beam width, peak and center were fitted by least squares to the six bright readings alone. The 130 second pulse is constant within 65 seconds of transit. For the [digitized flare](data/flare.tsv), one time unit is 6.6 seconds, the chosen maximum is at 437 units and the intensity outside the trace is set to zero. The full timing test moves the maximum from −620 to +620 seconds in steps of five seconds for both beam orders. For the timing sensitivity estimate in the findings, I required a beam width of 35 to 41 seconds, a squared error sum within 4 of the free Gaussian fit and at most 10% intensity variation over 72 seconds.

In the [later program](http://naapo.org/~rchilders/N50CH_data/scans/jpg/folder.sp/sp-031.jpg), let `d = (x − B) / s` for signed input `x`, background `B` and estimated noise `s`. For `|d| ≤ 3` the background changes by `ds/N`. The new variance is `[(M − 1)s² + (ds)²] / M`. For a larger value the noise stays fixed and the background changes by `sign(d) [3 + 0.4 (|d| − 3)] s/N`. I tested the defaults `N = 6` and `M = 60`, slower settings, freezes and variants in the order of operations.

Deterministic fits include a unit thermal variance term. The conditional simulations use noisy inputs, signed residuals consistent with each observed interval and resampling. The input signs are assumed for the bright readings. In the 130 second example with standard normal noise and a later second pass, the modeled chance of all six following readings staying below 2 was 0.377 for the 50 reading setting and below 0.001 for the fast defaults. This comparison is conditional on the fitted pulse and receiver rule. It cannot assign a probability to the source.

The filter calculation uses nine receiver rules, four pulses, both beam orders, gains of 0.9 and 1, four filter shapes, five intrinsic widths and 101 frequency offsets. Filter responses are rectangular, Gaussian and Butterworth of orders 3 and 6. Widths are 0, 1, 3, 6 and 10 kHz, with detuning from −5 to +5 kHz. The recorded oscillator changes are applied on each row.

With the fitted width and time fixed, I refitted a positive scale and retained squared error sums at most 11.55 with both adjacent channels below 5 during the event. A stricter subset requires the preceding and following readings below 2 and all six later readings below 3. The limits are selection criteria. They do not give a confidence level. `passband_cases.npy` uses the group and grid indices in `passband_groups.tsv` and `passband_grid.tsv`.

The drifting tone examples require both ends of each live interval to stay in channel 2 during the six readings. During the other pass the tone must be beyond the receiver edge wherever the source would reach one noise unit. Linear constraints give feasible slopes for ideal sharp filters. Reversing both frequency directions reverses the signs.

## Repeats, angular motion and physical limits

- The [repeat test](analysis/returns.py) intersects allowed 10 kHz intervals after correction for the observer's motion. It also allows constant drift between dates. The [long run comparison](analysis/background.py) fits two local profiles separated by 171.90 seconds. The primary screen tests 5,900 placements per channel across 50 channels. The fitted delay of 30.5 seconds uses two independently scaled profiles. The separate comparison at 28 seconds uses a preset offset near the observed delay. It omits positions overlapping Wow! and tests several caps, delays and definitions of strength. The windows overlap and the pair was selected by inspection.
- The [orbit examples](analysis/geometry.py) use an elliptical telescope response and a freely chosen circular orbit. An independent integration checks the positions. For the real catalogue test I used the minimum angle to either beam during the six exposures. The nearest dated record per object and the minimum over all records answer different questions.
- The [hydrogen calculations](analysis/physics.py) follow the definitions in [Méndez et al.](https://iopscience.iop.org/article/10.3847/1538-4357/ae8d24). I kept the weak inversion and superradiance examples separate. `radiated_power.tsv` assumes the quoted flux density across the stated bandwidth and isotropic emission. `tube_centers.tsv` measures timing from the plotted noise tube marks. The nearest reconstructed marks lie about 3,098 seconds before and 4,114 seconds after Wow!
- The [Parkes search](analysis/green_bank.py) tests Gaussian widths of 1.2, 2.1 and 4.1 km/s with a local linear background. Each comparison repeats the maximum over widths and positions. The narrower test uses 98 comparison intervals. The additional fits to Parkes and Green Bank use a narrow line and a polynomial at the same time. I scaled Green Bank on the bright gas within 20 km/s of zero and excluded the instrumental channel near −71.6 km/s.
- The [Gaia comparison](analysis/stars.py) uses the two J2000 rectangles. The grid places 255 pairs in disjoint areas including the target. The error cut and linear proper motion calculation test sensitivity to the catalogue measurements. Regions near a dense stellar field need local comparisons. The Green Bank footprint uses a circular beam with full width at half maximum `12.60 / frequency_in_GHz` arcmin. Integration over solid angle and a separate grid check agree within 0.0001 of the total area.

## Green Bank spectra

I tested a fixed receiver frequency and a frequency fixed relative to the Solar System barycenter. For each 1977 assignment I used the ratio of the 2022 and 1977 observer corrections toward the target. Comparison scans use the same proposed receiver track. The [track calculation](analysis/coordinates.py) also checks the pointing correction for each observation against [the input values](data/gbt_track.tsv).

The fine search covers ±10 kHz about each center. It tests four and sixteen integrations at rates up to about ±4 Hz/s. Faster trials use four integrations at absolute rates of 5 to 40 Hz/s in steps of 1 and 42 to 180 Hz/s in steps of 2. The fast test removes stationary structure and can attenuate a real signal. The frequency and rate grids leave gaps.

The slower search removes the smooth spectrum, uses a robust estimate of the local scatter and follows trial shifts between the first and last integrations. The combined search also stacks six scans in a given direction. The central instrumental frequency is 1420.8984375 MHz. The fine mask extends 60 Hz to either side. The medium mask removes that bin. Fine and medium thresholds are 10 and 7 respectively. Scores are screening statistics. The synthetic tests check recovery of strong tracks in copies of scan 16. They do not establish a completeness or flux limit.

The strongest slow target trial selected the center of a ±100 Hz interval. I found the strongest stationary bin in this interval separately in each scan, then fitted a quadratic to the six comparison frequencies against time. The target points were excluded from the fit. All 12 scans contributed to the initial search, so this is a check of a selected feature.

At medium resolution I combined 1, 2 or 4 bins across 67 or 279 integrations. For the strongest four bin feature, I paired every target with its following comparison, varied the polynomial background and calculated all 64 sign choices of the six differences.

## Check the original files

The commands below are optional. They use the network only where indicated. Source caches stay under `build/`. The [data guide](original_data/README.md) gives the providers, terms, file definitions and checksums. Full reconstruction of hand readings from every historical page, extraction of the published plot coordinates and selection of the original orbit catalogue are outside the offline run. The numerical inputs for those steps are supplied.

### Ohio printout and surveys

```sh
python -m analysis.sources event
python -m analysis.printout
python -m analysis.sources lab
python -m analysis.maps --lab-only
python -m analysis.sources hi4pi
python -m analysis.maps --all-lags
```

The event command downloads the original image and the three PHL files. The comparison uses the checked time and oscillator entries and the manual cell decisions. The survey commands download about 141 MB for LAB and 855 MB for HI4PI. They check hashes before interpreting the data. The CDS tiles have a full 512 by 512 pixel array without the final FITS block padding. The reader checks the exact byte count, pixel format, coordinates and tile index. The map comparison checks the sampled spectra and the 138 combinations of date, survey and time shift.

Use `python -m analysis.sources scans` to retrieve the 90 archive pages used for the August fields. The groups `other_pages` and `season` are separate downloads for supporting material. Append `--verify-only` to check files already present. The eight `reference` entries are citations and hashes. Visit those sources directly. If an archive changes a file, inspect the difference before using a replacement.

### Gaia

```sh
python -m analysis.stars --archive
```

This checks the seven queries against ESA. It can reuse CSV files in `build/gaia/`. If a rectangular query times out the retry adds an enclosing cone while retaining the original rectangular limits. Comparisons use the catalogue identifier and selected fields, independently of row order.

### Green Bank

The full source check requires extra Python packages. These commands retrieve about 1.2 GB of selected blocks and medium files from Berkeley. The second command compares the supplied powers with the source and reconstructs all 14 fine windows. The last command reruns the wider search.

```sh
python -m pip install requests==2.32.2 lz4==4.3.2 h5py==3.15.1
python -m analysis.green_bank_source --download
python -m analysis.green_bank_search --wide
```

If you have the original HDF5 files, use `--directory DIRECTORY` in place of `--download`. Add `--scan 16` to test one scan. The wider search needs all 12 fine scans. The offline `--full` run checks the 488 records for the lower receiver window and reruns the medium tests directly from the supplied powers.

### Dated satellite records

Obtain the listed files under the [provider's terms](https://planet4589.org/space/ele.html). Retain file names such as `S04478` or `S04478.txt`. Use the directory containing them in place of `DIRECTORY`.

```sh
python -m pip install sgp4==2.25
python -m analysis.elements DIRECTORY --object 04478
python -m analysis.elements DIRECTORY --whole-page
```

The source reader matches both line identifiers and the recorded pair digest. It uses SGP4 with WGS72 constants and the observer and beam positions at the recorded times. The whole page test needs records for the 275 objects with usable orbits. This test can check a propagation. It cannot make an old orbit accurate at the time of the event.

[Findings](FINDINGS.md) · [Original data and credits](original_data/README.md) · [README](README.md)
