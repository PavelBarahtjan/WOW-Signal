# What can the Wow! signal tell us?

**The source remains unknown.** I found a reason to search a second frequency and a problem with the duration of one published flare model. Neither result identifies a transmitter.

[Observation](#what-did-big-ear-record) · [Frequency](#what-frequency-should-we-search) · [Duration](#why-did-big-ear-see-only-one-pass) · [Repeats](#did-it-repeat-in-august) · [Satellites](#could-a-satellite-fit-the-crossing-time) · [Hydrogen](#could-it-have-been-hydrogen) · [Stars](#does-a-star-match) · [Green Bank](#did-green-bank-see-it-again)

## What did Big Ear record?

The [Ohio printout](https://ohiomemory.org/digital/collection/p267401coll32/id/12429) contains six strong readings in channel 2. The telescope integrated the power for 10 seconds and the computer printed one character per channel about every 12 seconds. Each character gives an interval. For instance, U means at least 30 and less than 31 times the estimated noise, while a blank means less than one.

Big Ear had two beams. A point on the sky would cross them about 172 seconds apart. The [computer recorded the magnitude of the difference](https://www.bigear.org/Wow30th/wow30th.htm), so the sign that would tell us which beam detected the signal is missing. The same six readings therefore give two possible positions.

| Possible beam | Right ascension, J2000 | Declination, J2000 |
|---|---|---|
| Positive | 19h25m26s ± 5s | −26°57′ ± 20′ |
| Negative | 19h28m18s ± 5s | −26°57′ ± 20′ |

I used the two [Arecibo Wow! Project positions](https://phl.upr.edu/wow/data), which are 38.33 arcmin apart on the sky. The fitted transit falls near 03:16:01 UTC on 16 August 1977, or 22:16:01 on 15 August in Ohio standard time.

Two readings stand out in the other 49 channels. Channel 7 reached 6 at Q and channel 16 reached 7 at U. Four cells outside channel 2 reached at least 6 on the page. Six of 77 overlapping windows of six rows contained two or more such cells. I see no clear evidence for a simultaneous increase across the receiver. A local disturbance affecting one channel could still produce a narrow peak.

## What frequency should we search?

The paper gives the channel number and a local oscillator setting. Turning these into a sky frequency requires the order of the filters and the direction in which the receiver shifted frequencies. [Méndez et al., Eq. 5](https://arxiv.org/html/2508.10657v1) places channel 2 at 1420.7256 MHz at U. Reversing both directions and using a different reference gives 1419.9856 MHz. The difference is 740 kHz, or 74 channel widths.

I asked whether hydrogen in the Milky Way could help distinguish these settings. As Big Ear scanned across the Galaxy, the two beams saw different gas velocities and brightness temperatures. This should produce a pattern across the 50 channels. I calculated that pattern from two hydrogen surveys and compared it with the [Ohio records](https://ohioargus.org/~rchilders/).

[![The observed Galactic center pattern and predictions under two frequency conversions](figures/wow_calibration.png)](figures/wow_calibration.pdf)

**Fig. 1. The Galactic center scan resembles the lower frequency prediction.** A shows Big Ear codes on 15 August, capped at 3 and averaged over four successive rows. B and C show predicted differences between the beams from HI4PI. The labels give the implied channel 2 frequency at U. This field is well away from Wow! The gray scales use different units.

[![Correlations by date and by frequency offset in the two fields](figures/wow_august_frequencies.png)](figures/wow_august_frequencies.pdf)

**Fig. 2. The lower setting usually gave the highest correlation in August.** A and B compare two conversions with the best of the ten remaining choices on each date. C and D allow the frequency offset to vary. The horizontal axes give the band center offset from 1420.4056 MHz at oscillator settings of 120.000 and 120.180 MHz. The model gives each new reading a weight of 1/50 when updating the background.

| Survey and field | Dates on which 1419.986 ranked first out of 12 | Mean correlation at 1419.986 | Mean correlation at 1420.726 |
|---|---:|---:|---:|
| HI4PI, Galactic center | 11 of 12 | 0.432 | 0.038 |
| HI4PI, near Wow! | 11 of 11 | 0.138 | −0.024 |
| LAB, Galactic center | 11 of 12 | 0.246 | 0.075 |
| LAB, near Wow! | 8 of 11 | 0.105 | 0.005 |

The wider field contributed 4,254 readings. In the 1,053 readings around Wow! I left out channel 2 throughout. The two surveys used different telescopes, but both tests use the same Ohio sheets. Several dates cover the same gas. The [correlations near Wow!](results/frequency_ranks.tsv) are small.

I also let each combination of directions choose its own offset. Using channels 8 to 43 on 13 to 17 August, the lower model chose an offset of −2 kHz. With this offset fixed, the correlation was 0.380 on the other seven dates in the wider field and 0.158 near Wow! The best of the other directions reached 0.066 and 0.003. I selected these comparisons after seeing the data.

### The closest readings give a different answer

I removed channel 2 and the six rows containing the signal. For the 76 remaining rows of the event page, the lower setting ranked first in HI4PI and fifth in LAB. I then restricted the comparison to the 12 rows immediately before and the 12 immediately after the signal.

| Selection on 15 August | HI4PI at 1419.986 | HI4PI at 1420.726 | LAB at 1419.986 | LAB at 1420.726 |
|---|---:|---:|---:|---:|
| All 76 rows outside the signal | 0.098 | 0.024 | 0.002 | 0.039 |
| Closest 24 rows together | 0.043 | 0.084 | 0.010 | 0.055 |
| Same 24 rows centered separately on each side | 0.054 | −0.004 | 0.042 | −0.029 |

**Both surveys ranked the published setting first for the closest 24 rows taken together.** The difference between the average spectra on the two sides accounted for this advantage. Removing that difference favored the lower setting over the published one, although another setting ranked first. The subtraction could remove real emission. On the eight other dates with comparable coverage, the lower setting beat the published one seven times in HI4PI and six in LAB.

The result also depends on how quickly Big Ear updated its background estimate. With a weight of 1/6, the lower setting ranked first on only 2 of 11 nearby dates in HI4PI and 3 of 11 in LAB. With the slower update, moving the assumed pointing 24 seconds later reduced the HI4PI count from 11 to 9. I would keep both frequencies in a search.

### Does the pattern move between dates?

[![Measured and predicted shifts in the printed channel pattern between dates](figures/wow_print_motion.png)](figures/wow_print_motion.pdf)

**Fig. 3. The printed pattern moves by a fraction of a channel.** A compares 18 and 21 August without using either sky survey. The best shift was −0.76 of a channel. The lower setting predicted −0.73 and the published setting predicted close to zero. B shows 11 pairs of dates at four declinations in the Galactic center field.

The lower setting fit better in 10 of 11 pairs. A change of 24 seconds in the relative timing reduced this to 3 of 11. The pairs share observations. A constant frequency offset cancels in this test, so it can help with the direction of a change but cannot set the absolute frequency. [See the pair comparisons.](results/motion_pairs.tsv)

### Did the receiver settings stay the same?

The September comparison was weak. In December the best fit had the August directions, with a different reference. A January 1978 comparison in channel 24 placed a feature near the local hydrogen peak with the later directions and a reference of 119.900 MHz.

The [midnight page](http://naapo.org/~rchilders/N50CH_data/scans/jpg/folder.025/025-633.jpg) marks the change to 18 February 1978. Both clocks continue across the 59 joins between the 60 sheets, although some machine messages still give the previous date. For the morning scan, using the clock to locate the beams favored the later directions at 119.896 MHz, with a correlation of 0.217. Carrying the five minute pointing correction from August into February gave 0.056 and a different channel order. A setting inferred in February cannot settle the August frequency.

## Why did Big Ear see only one pass?

Channel 2 was blank in all six readings around either possible time of the other crossing. Across channels 1 to 3 the largest reading was below 2 noise units for the earlier pass and below 3 for the later pass.

[![The six readings, two possible times of the second pass and illustrative drifting tones](figures/wow_two_passes.png)](figures/wow_two_passes.pdf)

**Fig. 4. Short emission or a change in frequency can hide the other pass.** A to C show one observation and two possible beam orders. Black points mark printed intervals. The curves show a flare from [Méndez et al., Fig. 8](https://iopscience.iop.org/article/10.3847/1538-4357/ae8d24) and a Gaussian burst with a standard deviation of 60 seconds. Both peak at transit. D and E show two examples of a tone drifting out of the receiver. The drift was not measured.

A steady source gave a fitted crossing width of 37.9 seconds at half height. A source emitting for 130 seconds gave the same six expected readings. A smooth burst can fit them equally well with a small change in the assumed beam width. While six sampling intervals cover about 72 seconds, the source could have been emitting for longer.

The Gaussian fit to the published flare has a standard deviation near 199 seconds, or about 469 seconds at half height. At the other crossing the source would still be bright. With equal gains and a simple beam, the predicted peaks were 19.5 or 20.7 noise units. Substituting the measured [1994 response to OY372](https://www.bigear.org/Wow30th/OY372L.GIF) gave values from 17.5 to 23.5. The beam in 1977 may have differed.

### What should the computer have printed next?

[![Two receiver models applied to the six bright readings and the six that followed](figures/wow_receiver_memory.png)](figures/wow_receiver_memory.pdf)

**Fig. 5. The readings after the signal constrain the background update.** A and B show fits to a 130 second pulse and the next six predictions. The other beam passes later in this example. C and D show the smallest retained peak across channels 1 to 3 in the other pass. Shading marks the region below the upper limit from the printout.

In channel 2 the first reading after `6EQUJ5` is blank. The next five are `1 1 blank blank 1`. The [August heading](http://naapo.org/~rchilders/N50CH_data/scans/jpg/folder.wow/wow-001.jpg) lists ten minutes for the background and noise estimates, about 50 readings. A [1985 program listing](http://naapo.org/~rchilders/N50CH_data/scans/jpg/folder.sp/sp-031.jpg) gives adjustable defaults of 6 and 60. Ehman also described freezing the estimates during strong signals.

Applying the later defaults to the example in Fig. 5 predicted 4.4 noise units immediately after the six and a peak of 7.4. Neither is present. The slower setting predicted 0.7 and 1.0. Freezing the estimates during strong signals can also leave the readings quiet. In [simulations with noisy inputs](METHODS.md#pulse-shape-and-receiver), the fast defaults again predicted a much larger response than was observed. The signs of the original readings, prior background and noise are unknown.

I varied the receiver response, filter shape, line width, position within the channel and gain in the other beam. For each source and beam order I tested 36,360 combinations. The table gives the **lowest predicted peaks among retained fits**, in receiver noise units.

| Source centered at transit | Other pass earlier | Other pass later |
|---|---:|---:|
| Steady emission | 14.80 | 12.61 |
| Published flare | 9.65 | 8.43 |
| Gaussian burst, standard deviation 60 s | 0.26 | 0.30 |
| Constant emission for 130 s | 0.00 | 0.00 |
| Observed upper limit | 2 | 3 |

These comparisons assume a fixed frequency at the telescope and 90% or 100% relative gain in the other beam. A different flare time could dim the other pass. Moving the peak far enough also changes the intensity during the six readings. When I allowed at most 10% variation over 72 seconds and kept good fits with beam widths of 35 to 41 seconds, the weakest returns still reached 15.5 or 16.8 noise units. The [pulse fits](results/pulse_models.tsv) and [filter tests](results/passband.tsv) challenge this particular long flare at transit. Shorter hydrogen bursts remain possible.

### Could a transmitter do this?

A short transmission could fit. As [Gray and Marvel](https://www.bigear.org/Gray-Marvel.pdf#page=2) pointed out, a continuous tone near the edge could leave the receiver before the other pass. With sharp filters and the recorded tuning changes, examples near −90 or +143 Hz/s work under the published channel order. The signs reverse for the lower conversion. Earth's motion alone gives a much smaller change, about −0.13 Hz/s. The printout does not resolve a drift or modulation.

## Did it repeat in August?

[![Channel 2 on four August dates with allowed frequency intervals for the weak candidate](figures/wow_archive.png)](figures/wow_archive.pdf)

**Fig. 6. The weak pair on 13 August is offset in time and frequency.** A to D show channel 2. The vertical scale changes for 15 August. Gray lines mark possible transit times. Blue lines give the fitted times on 13 August. E and F show allowed frequencies for a constant tone relative to the Solar System barycenter, assuming rectangular 10 kHz filters.

On [13 August](http://naapo.org/~rchilders/N50CH_data/scans/jpg/folder.013/013-282.jpg), two groups of weak readings, `43` and `324`, had their strongest values 179 seconds apart. A joint fit with the beam spacing fixed put the pair 30.5 seconds late, about 6.8 arcmin along the scan. Big Ear was pointing 20 arcmin farther north. The frequencies compatible with those marks and with Wow! missed one another by 3.1 kHz under the published conversion and by 10.9 kHz under the lower one. A slow drift can connect the dates, but would be too small to explain a missing pass 172 seconds away. [See the drift intervals.](results/multi_date_drift.tsv)

I picked this pair after looking at the data. At a selected 28 second shift, only one of 295,000 overlapping placements in the long run matched its average fitted strength when I capped the codes at 4. At the expected time, 28,306 did. Reducing each cell to blank or marked gave 1,583 at the selected shift. The result depends on the choice of shift and score. The counts describe overlapping trials chosen after inspection and cannot give a false alarm probability.

On 17 August the telescope returned to the original declination. Within one minute of the three possible peaks the largest reading in channels 1 to 3 was 2. Following a fixed receiver frequency at the channel center gave 1,393 other ten second exposures in the original run. No other six successive readings reached 5 throughout. The computer could remove a constant background. I would check the weak pair again if better timing records become available. The present evidence falls short of a repeat detection.

## Could a satellite fit the crossing time?

[![Constructed circular orbit and a stationary sky source crossing two elongated beams](figures/wow_crossing.png)](figures/wow_crossing.pdf)

**Fig. 7. A constructed orbit fits the crossing time.** A shows the two 8 by 40 arcmin beams. A source fixed on the sky crosses both. The example orbit moves mainly along the taller axis of one beam. B compares the predicted readings for the two paths.

A circular orbit at a chosen distance of 20,000 km from the telescope gave a width of 37.9 seconds. I chose the orbit, timing and emission frequency. This example shows why one crossing time cannot set a lower distance limit beyond the Moon. It supplies no evidence for a particular spacecraft.

[![Nearest approach to either beam for 275 objects and 20 orbital records for Kosmos 482](figures/wow_orbit_distances.png)](figures/wow_orbit_distances.pdf)

**Fig. 8. No tested orbit placed an object in either main beam.** A uses the nearest dated record for each object. B uses all 20 records for Kosmos 482 within 30 days. Each point gives the minimum angle during the six exposures. Diamonds mark the smallest angles.

I looked for records of 636 selected objects in [Jonathan McDowell's archive](https://planet4589.org/space/ele.html). I found 1,897 usable records for 275 objects within 30 days, but just 75 objects had a record within a day. Using the closest date for each object, INTELSAT III F-8 came nearest at 13.18°. The larger beam dimension at half power was about 0.67°. Restricting both lines to valid checksums left 875 records for 118 objects and the same closest distance.

One orbit for Kosmos 482 gave 3.95°. It was nearly 22 days old. The nearest records on either side of the observation put it more than 96° away. Old orbits can give poor predictions. The [object list](results/sky_objects.tsv) leaves large gaps. Other objects, sidelobes, reflections and terrestrial interference remain possible.

## Could it have been hydrogen?

At 338 Jy and a circular diameter of 1.1 arcmin, the inferred brightness temperature is about 47,000 K. A thermal hydrogen line 10 kHz wide gives about 97 K. A compact cloud in thermal equilibrium would have difficulty producing both. Those flux and size estimates come from the [Arecibo project](https://phl.upr.edu/wow/data). A limit along the scan gives little information about the perpendicular size. For an 8 by 40 arcmin source the brightness estimate falls to 178 K.

Stimulated emission could produce a much brighter line. I checked the scale of two examples in [Méndez et al.](https://iopscience.iop.org/article/10.3847/1538-4357/ae8d24) separately. Their weak inversion gives a weighted population excess of about 4.35 × 10⁻⁷. The superradiance example gives an inverted column of 6.60 × 10¹¹ atoms per cm² per frequency slice. Combining the same weak inversion with all 1.8 million slices in a 10 kHz band would require a hydrogen column of about 2.73 × 10²⁴ atoms per cm². This last calculation assumes the same inversion in two different models. We have no measurements of the density, occupied bandwidth or geometry of such a source.

[![Parkes feature near minus 74 km per second and six nearby Green Bank spectra](figures/wow_hydrogen.png)](figures/wow_hydrogen.pdf)

**Fig. 9. A weak Parkes feature has no clear Green Bank counterpart.** A shows the Parkes position near the northern end of the negative beam region. B shows the six Green Bank target scans and their mean. The dashed curves show a narrow component after removal of a smooth local background. One instrumental bin is masked. The temperature scale in B is approximate.

If the line was hydrogen, the two frequencies imply velocities near −74 or +82 km/s relative to the local standard of rest. I searched ten Parkes positions. In windows of ±2 km/s, 48 of 98 comparison windows matched or exceeded the strongest narrow peak near −74 km/s and 62 of 98 did so near +82 km/s. In a wider ±6 km/s search, a feature at +84.91 km/s was stronger than all but one of 34 controls. I would check this feature in another telescope beam. I tried several widths, positions and velocity intervals, and the fits share background channels. [Both sets of controls are included.](results/gas_summary.tsv)

Near −74.2 km/s, a local fit at the northern Parkes position gave 0.313 K km/s. The Green Bank mean gave 0.0026 K km/s, with a scatter of 0.0158 K km/s across 179 control centers. Different beams and baseline removal limit the comparison. A small cloud could be diluted, and neither survey could observe a brief event in 1977.

## Does a star match?

[![Gaia velocity matches in the two regions and the distribution of counts in nearby fields](figures/wow_gaia_fields.png)](figures/wow_gaia_fields.pdf)

**Fig. 10. Similar counts occur in nearby fields.** A shows stars with velocities from −90 to −78 km/s in Gaia DR4. The circle gives the Green Bank half power footprint and the cross marks the target. B shows the number of matches in each of 254 nearby pairs of regions of the same size.

For hydrogen at rest with a star, the published setting would imply a velocity near −84 km/s relative to the Sun. I found one match among 57 stars in Gaia DR3 and six among 138 in DR4 within ±6 km/s. About three would be expected from the surrounding DR4 field. Of 254 nearby pairs of boxes, 29 contained at least six. Requiring a reported velocity error of at most 3 km/s left two of 45. At least two such matches occurred in 57 comparison pairs.

The lower setting gives a velocity near +72 km/s. Two stars passed the same ±6 km/s cut and 220 of 254 pairs had at least two matches. The [2022 target star](original_data/gaia.tsv), Gaia DR4 source 6766185791864654720, has a measured velocity of −14.5 ± 2.2 km/s. A transmitter could choose its own frequency. Matching a stellar velocity requires an assumption about the emitted frequency. I found no compelling candidate among these stars.

## Did Green Bank see it again?

I searched 12 [Green Bank scans from 21 May 2022](https://seti.berkeley.edu/wow/), six on target and six in comparison directions. The target scans provide about 29 minutes at the finer resolution. At six initial frequency assignments, no individual fine search or combined scan reached the screening score of 10. I recovered all 48 strong synthetic tracks inserted into copies of one scan. The additional lower frequency test recovered eight more.

[![A narrow line follows a single frequency track in both the target and comparison pointings](figures/wow_gbt_line.png)](figures/wow_gbt_line.pdf)

**Fig. 11. The line near 1419.987 MHz followed the same path away from the target.** A shows the peak in the selected interval in each scan. The dashed curve is a quadratic fit to the comparison scans alone. B shows the peak scores. Several individual peaks are below the screening threshold.

The strongest lower frequency trial came from target scan 26. The line moved by about 36 Hz across the observations. It also appeared 7.5° to 9.1° away from the target. Fitting just the comparison scans predicted all six target frequencies to within 2.27 Hz, less than one 2.79 Hz bin. I selected this interval after seeing the peak. The [peak measurements](results/gbt_line_peaks.tsv) and [predictions](results/gbt_cross_prediction.tsv) are consistent with interference or an instrumental signal. I found no link to 1977.

A broader peak near 1420.733929 MHz also appeared in the comparison scans. The average difference between six paired measurements was 0.018 percentage points with a standard error of 0.036. Three pairs were positive. A different local background fit largely removed the target peak.

## What would help most?

A dated measurement of a known test tone in August 1977 would help more than another fit to the six readings. The first oscillator, filter order and actual receiver settings would also be useful. For the satellite test, a position and velocity close to 03:16 UTC would be much more reliable than an orbit several weeks old.

The nominal Green Bank half power circle covered 9.49% of the combined rectangle area. The fraction of sky covered does not give a probability for the source location. [Ten proposed pointings](results/pointings.tsv) cover both regions at more than half response for the assumed circular beam. I would observe both frequencies from separate sites at the same time and retain the waveforms, polarization, precise timing and comparison fields. A repeat at two sites could help place the source. Establishing a technological origin would still require evidence specific to a transmitter.

[Methods](METHODS.md) · [Data and credits](original_data/README.md) · [Key results](results/key_results.tsv) · [README](README.md)
