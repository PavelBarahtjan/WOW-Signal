# Original data and credits

The Ohio State University Radio Observatory, generally known as Big Ear, recorded the signal. I transcribed and analyzed the surviving paper records. No voltage recording was available to me.

This directory contains numerical selections, transcriptions and source lists. [Processed inputs](../data/) are separate from [results calculated here](../results/). The files distributed by observatories, catalogues and archives remain subject to their own terms. Please cite the people who made the observations and data products if you use them.

## What came from where

| Observation | Supplied here | Original source |
|---|---|---|
| The 15 August 1977 event | [82 rows and 50 channels](event.tsv), [clock and oscillator](clock.tsv), [12 visual checks](marked_cells.tsv) | [Ohio Memory, item 12429](https://ohiomemory.org/digital/collection/p267401coll32/id/12429) and the [Ohio SETI data](https://github.com/planetaryhablab/Ohio-SETI) |
| Other Big Ear observations | [August readings](../data/scans.tsv), [full run](../data/long_run.tsv), [calendar checks](../data/february.tsv) and selected later scans | [Ohio Radio Observatory digital archive](https://ohioargus.org/~rchilders/) |
| Galactic hydrogen | Spectra evaluated at the two beams, with velocity axes in km/s | [HI4PI at CDS](https://alasky.cds.unistra.fr/HI4PI/C_HI4PI_HI/properties) and [LAB at NASA LAMBDA](https://lambda.gsfc.nasa.gov/product/foreground/fg_LAB_HI_Survey_info.html) |
| Parkes hydrogen measurements | [Ten spectra](parkes.tsv) and [sky positions](parkes_positions.tsv) | [GASS III, Bonn H I Profile Search](https://www.astro.uni-bonn.de/hisurvey/AllSky_profiles/) |
| Green Bank, 21 May 2022 | Selected [fine](gbt_fine.npz) and [medium](gbt_medium.npz) powers, [file list](green_bank.tsv) and [block positions](green_bank_blocks.tsv) | [Breakthrough Listen release](https://seti.berkeley.edu/wow/) and [Berkeley data files](https://bldata.berkeley.edu/6EQUJ5/6EQUJ5_GBT/) |
| Stellar velocities | [Catalogue measurements](gaia.tsv) and [seven queries](gaia_queries.tsv) | [ESA Gaia archive](https://gea.esac.esa.int/archive/) |
| Historical orbits | [Source list](orbit_sources.tsv), [object selection](../data/satellites.tsv), [calculated separations](../data/distances.tsv) and [excluded records](../data/mismatches.tsv) | [Jonathan McDowell, General Catalog of Artificial Space Objects](https://planet4589.org/space/gcat/) and [orbital elements](https://planet4589.org/space/ele.html) |

[The source register](sources.tsv) gives a URL, a local file name and a SHA256 digest for each of 1,598 external files. The counts below refer to files consulted for this analysis. Some provide context or a cross check. They are not independent observations.

| Group | Files | Use |
|---|---:|---|
| `event` | 4 | Ohio Memory image and three formats of the same Ohio SETI page |
| `scans` | 90 | Pages contributing rows to the August sky comparison |
| `other_pages` | 383 | Additional pages inspected for coverage, timing, receiver settings and other signals |
| `hi4pi` | 813 | FITS tiles for the two August fields |
| `lab` | 1 | HEALPix distribution of the LAB survey |
| `season` | 299 | Additional survey tiles used for the later comparisons |
| `reference` | 8 | Instrumental, survey and literature references, including the satellite catalogue |

The Green Bank, Parkes, Gaia and orbit lists have separate records because the selection within each source matters. [SHA256SUMS](../SHA256SUMS) covers the distributed files. A checksum identifies a particular file. It cannot establish that an observation or interpretation is correct.

## The Ohio record

The [Ohio History Connection catalogue](https://ohiomemory.org/digital/collection/p267401coll32/id/12429) lists the North American Astrophysical Observatory as creator and the *North American Astrophysical Observatory Records* as the collection. Jerry R. Ehman recognized and marked the signal. See [his account of the observation](https://www.bigear.org/Wow30th/wow30th.htm). The catalogue specifies research access. I have linked the scan and supplied numerical readings. The image itself is not distributed here.

In `event.tsv`, `row0` starts at zero and channel numbers start at one. A dot represents a blank. Each string contains 50 positions. The 1977 clock gives the end of each exposure in Eastern Standard Time. The row with U ended at 22:16:10 EST. Its oscillator setting was 120.185 MHz. The first oscillator and the filter order are separate questions.

I compared the page with the CSV, text and IDL files from the [Planetary Habitability Laboratory, University of Puerto Rico at Arecibo](https://github.com/planetaryhablab/Ohio-SETI). The register fixes the repository revision used. All 4,100 power codes and 82 CSV times agree after checking ambiguous marks. At row 13, 22:06:49 EST, I read 120.167 MHz on the page. The CSV and IDL file give 120.162 MHz. I used the page reading. This row lies well before the signal. The IDL file assigns 1420.4556 MHz and 54 Jy to channel 2 at U. The [September 2026 Arecibo Wow! Project table](https://phl.upr.edu/wow/data) gives a different calibration. These products describe the same observation.

The wider comparison uses the [Big Ear archive maintained by R. Childers](https://ohioargus.org/~rchilders/), including [page wow-034](http://naapo.org/~rchilders/N50CH_data/scans/jpg/folder.wow/wow-034.jpg). Page identifiers in the tables match the file names in the register. `scans.tsv` has 5,667 rows including the 12 initial readings in each of 30 runs. The two fields contribute 4,254 and 1,053 scored rows. Time is in seconds from midnight EST at the start of 15 August, including the date offset. P and N denote the two beams. Columns ending in `_kms` give the projected velocity correction.

The larger screen in `long_run.tsv` has 5,974 rows from 73 sheets. The two selections overlap. They should not be added together. Most readings outside the event page were obtained from scans by character recognition. Faint ink, overprinting and handwritten marks make individual low codes less reliable. `excluded` records cells left out of the background screen.

## Hydrogen surveys

- **HI4PI** combines Effelsberg and Parkes observations. Credit the [HI4PI Collaboration, *Astronomy & Astrophysics* 594, A116 (2016)](https://doi.org/10.1051/0004-6361/201629178). I used the [CDS HiPS cube](https://alasky.cds.unistra.fr/HI4PI/C_HI4PI_HI/properties), identifier `ivo://CDS/C/HI4PI/HI`, prepared by M. Buga at CDS, copyright CNRS/Unistra. The cube credits Benjamin Winkel. The August files are order 2 tiles 112, 113 and 114, frames 370 to 572, and tile 187, frames 372 to 575.
- **LAB** is the Leiden/Argentine/Bonn Survey of Galactic H I. Credit [Kalberla et al. (2005)](https://ui.adsabs.harvard.edu/abs/2005A%26A...440..775K), [Bajaja et al. (2005)](https://ui.adsabs.harvard.edu/abs/2005A%26A...440..767B) and the Leiden/Dwingeloo observers Dap Hartmann and W. Butler Burton. I used the [maps prepared by Land and Slosar](https://arxiv.org/abs/0706.1703), distributed by [NASA LAMBDA](https://lambda.gsfc.nasa.gov/data/foregrounds/HI/lab_healpix.tar.bz2). This work uses the [HEALPix](https://healpix.sourceforge.io/) pixelization.
- **GASS** is the Parkes Galactic All Sky Survey. Credit [McClure-Griffiths et al. (2009)](https://ui.adsabs.harvard.edu/abs/2009ApJS..181..398M), [Kalberla et al. (2010)](https://ui.adsabs.harvard.edu/abs/2010A%26A...521A..17K) and [Kalberla and Haud (2015)](https://ui.adsabs.harvard.edu/abs/2015A%26A...578A..78K). The Bonn service provides the GASS III profiles used here. Each has 971 samples of brightness temperature in kelvin against velocity relative to the local standard of rest. The input uses Galactic longitude, latitude and a 0.2° beam setting. `parkes_positions.tsv` gives the returned coordinates, beam setting and hashes of the original text responses. The analysis uses the GASS section only. HI4PI and GASS share Parkes data.

[The survey code](../analysis/maps.py) interpolates and averages the survey measurements over the two beam tracks. `plane.npz` and `near.npz` in [data](../data/) contain the HI4PI results in the row order of each field. `lab.npz` follows the combined order. Each file has `velocity` in km/s and `kelvin` indexed by beam, row and velocity. These are reduced spectra. The full maps stay with the archives.

`season.npz` contains measured marks and oscillator settings, page and row numbers, coordinates, velocity corrections and sampled spectra for the September, December and February checks. The [59 joins between February sheets](../data/february.tsv) record the two clocks across consecutive pages. These later comparisons start from the selected rows and spectra.

For 17 January 1978 I read channel 24 and the oscillator settings of 119.723 and 119.722 MHz from [Méndez et al., Figs. 5 and 6](https://arxiv.org/pdf/2508.10657v1). I sampled HI4PI at right ascension 01h18m10s and declination −23°53′04″. The [source list](sources.tsv) gives the 17 files from `Npix139_464.fits` to `Npix139_480.fits`. The two rows of `Jan_cloud` in `season.npz` give velocity in km/s and brightness temperature in kelvin.

## Green Bank

I used only the Green Bank Telescope files from the observations described by [Pérez et al. (2022)](https://doi.org/10.3847/2515-5172/ac9408). Credit the Breakthrough Listen team and the Green Bank Observatory. The Allen Telescope Array data from the same campaign are outside this analysis.

Even scans 16 to 26 point at 2MASS 19281982-2640123. Odd scans 17 to 27 are comparison observations. Each file list entry gives the URL, start in MJD, integration time in seconds, first frequency and spacing in MHz, pointing, array limits and the digest of the selected powers. `src_raj` is in hours and `src_dej` is in degrees. In the HDF5 dataset `/data` the selection is `[:, 0, channel0:channel0+channels]`, with zero based channel indices.

| Product | Samples per scan | Channels per sample here | Spacing |
|---|---:|---:|---:|
| `rawspec.0000.h5` | 16 | 24,576 | 2.79397 Hz |
| `rawspec.0002.h5` | 279 | 1,024 | 2,861.02 Hz |

Both NumPy files contain `power` in scan, time and channel order. The selected float32 powers are unchanged. The two products use the same telescope time. Each selection hash uses little endian float32 values in row order. The medium file digest also covers the full HDF5 file. For the much larger fine files, `green_bank_blocks.tsv` records the byte ranges and SHA256 digest of each of 192 compressed chunks. It also gives the first channel of each of 14 search windows. Each window is 24,576 channels wide. Columns ending in `_bary` follow the assumed barycentric frequency and `_receiver` indicates a fixed frequency at the telescope.

The bundled fine data cover the receiver window at 1419.9856 MHz. [The wider screening table](../data/green_bank_trials.tsv) records the maxima, trial counts, stacked results and synthetic checks across all windows. [The source reader](../analysis/green_bank_source.py) can recover all windows from the original files. [The search code](../analysis/green_bank_search.py) checks the 6,832 records. [The track table](../data/gbt_track.tsv) gives the frequency and drift predicted for the target and the velocity correction for each pointing.

## Gaia

This work uses data from the [European Space Agency Gaia mission](https://www.cosmos.esa.int/web/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.esa.int/media/gaia-data-processing-and-analysis-consortium). National institutions that participate in the Gaia Multilateral Agreement fund the consortium. Please follow the [Gaia credit instructions](https://www.cosmos.esa.int/web/gaia-users/credits) for the data release you use.

[The queries](gaia_queries.tsv) use the [ESA TAP service](https://gea.esac.esa.int/tap-server/tap/sync). They select measured radial velocities in a central cone from DR3 and DR4 and five control strips from DR4. The 44,460 rows include overlapping samples and two releases. Counting the rows as distinct stars would overestimate the sample size. Keep source identifiers as text. Coordinates are in degrees, proper motions in milliarcseconds per year and velocities in km/s. Empty fields indicate unavailable or unselected values.

The file records the original response hash and a second digest of all CSV lines, including the header, sorted as bytes with a final line feed after each line. The archive can return the same stars in a different order. [The check](../analysis/stars.py) matches each sample by source ID and compares the values used here.

## Orbits and published curves

Jonathan McDowell's [General Catalog of Artificial Space Objects](https://planet4589.org/space/gcat/web/cat/cols.html) and [historical element collection](https://planet4589.org/space/ele.html) provided the satellite records. The selection also considered the [August 1977 NASA satellite report](https://ntrs.nasa.gov/citations/19770026296). The source list covers 636 objects. Of the requested files, 609 contained data, 16 were empty and 11 were missing. The selection includes 312 objects with a possible crossing under a freely chosen orbital phase, three additional NASA examples and 321 objects selected for a wider check. For the wider check I included objects with an apogee of at least 8,000 km, a possible crossing of at least 15 seconds or incomplete geometry. The orbit files themselves are omitted. Check the provider's distribution conditions before reusing orbital elements.

`distances.tsv` records calculated angles, dates relative to the event, line numbers and SHA256 identifiers of the two line element pairs. It contains 1,897 matching records from 275 objects. The 24 rejected pairs in `mismatches.tsv` carry different catalogue numbers from the files in which they appeared. [The propagation code](../analysis/elements.py) checks individual pairs and recalculates angles from separately obtained records.

The following three inputs were measured from published plots.

- [OY372](../data/oy372.tsv) contains 48 measured markers from [Big Ear's 1994 beam response](https://www.bigear.org/Wow30th/OY372L.GIF).
- [The flare](../data/flare.tsv) contains 3,710 sampled columns from the theoretical curve in [Méndez et al., Fig. 8](https://iopscience.iop.org/article/10.3847/1538-4357/ae8d24). I used the curve to model the time course of a proposed flare.
- [Axis ticks](../data/tube_ticks.tsv) and [mark positions](../data/tube_pixels.tsv) come from the noise tube diagram in [Méndez et al., Fig. 4](https://arxiv.org/pdf/2508.10657v1#page=8). They give approximate times from a reconstruction. An original injection log would provide more precise timing.

[Return to the study](../README.md) · [Findings](../FINDINGS.md) · [Reproduction instructions](../METHODS.md)
