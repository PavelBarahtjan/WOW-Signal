# WOW! Signal

I’m Pavel Barahtjan, a biochemist with an interest in physics. I used AI (GPT-6.3 Astra, Persistent mode for a total of 10 hours) to try to shed some light on this cool mystery. I by no means claim to have solved it or similar. Also, I dont know if the math is correct, but I hope that this can be useful for someone.

On 15 August 1977, the Big Ear radio telescope in Ohio recorded six strong readings in one channel. Jerry Ehman circled them on the [printout](https://ohiomemory.org/digital/collection/p267401coll32/id/12429) and wrote “Wow!” next to them.

| Reading | 6 | E | Q | U | J | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Lower edge of the interval in noise units | 6 | 14 | 26 | 30 | 19 | 5 |

**I could not identify the source.** A short transmission and a short natural burst could both explain the observation. The six characters describe a change in power. The printout contains no message, measured frequency drift or other feature that points specifically to an extraterrestrial transmitter.

## Where I would look

I would search both **1419.986 MHz** and **1420.726 MHz**. The second is the [Arecibo Wow! Project estimate](https://phl.upr.edu/wow/data). I arrived at the first by asking whether hydrogen in the Milky Way could tell us how Big Ear was tuned.

![Big Ear’s printed pattern in the Galactic center field compared with the two hydrogen predictions](figures/wow_calibration.png)

[Open the vector figure](figures/wow_calibration.pdf). The left panel shows a different part of the sky scanned on 15 August. The middle and right panels show what Big Ear should have seen at the two settings. The quoted frequencies refer to channel 2 at the peak of Wow!

Across the August scans, the lower setting usually gave the better match. For the 12 readings just before Wow! and the 12 just after it, **both hydrogen surveys favored the published setting**. The result changed when I treated the two sides separately. The exact frequency at the time of the signal remains uncertain.

Big Ear had two beams. A steady source fixed on the sky should have appeared again about 172 seconds earlier or later if its frequency stayed in the receiver. Channel 2 was blank at both possible times. This missing second pass limits how long the source could have stayed bright at the same frequency.

## Data and findings

- [Findings and 11 figures](FINDINGS.md) cover the frequency, the missing pass, possible repeats, satellites, gas, stars and the 2022 Green Bank observations.
- [Original data and credits](original_data/README.md) identify the Ohio pages, sky surveys, telescope files and catalogues. The folder includes [all 82 transcribed rows](original_data/event.tsv), selected numerical measurements, queries, links and checksums. Larger archives and restricted material remain with their providers.
- [Methods and checks](METHODS.md) explain the assumptions, how to repeat each test and which steps start from processed data.
- [Key results](results/key_results.tsv) and [comparison tables](results/) give the numbers behind the figures.

## Reproduce the analysis

Use Python 3.12 in a fresh environment. From this directory, run

```sh
python run.py --verify
python -m pip install -r requirements.txt
python run.py --check --full --figures
```

Once the packages are available, the calculation runs offline. It writes to `build/` and checks the results against the supplied tables. For a shorter run, use `python run.py --check`. The [methods](METHODS.md) also describe how to check the original observations online.

## Use and credit

I hope this helps someone. Please feel free to use this work and build on it. If you publish results based on it, please give me proper credit and cite this repository.

**Suggested citation**  
Pavel Barahtjan (2026). *WOW! Signal*. [GitHub repository](https://github.com/PavelBarahtjan/WOW-Signal). Please include the commit you used. See [CITATION.cff](CITATION.cff).

My code is available under the [MIT License](LICENSE). I share my original analysis, text, results and figures under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Please also credit the [original data providers](original_data/README.md) and follow their terms.
