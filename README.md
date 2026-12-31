# Invisible radio lenses and nearby hot stars

**Are the invisible gas clouds that bend radio light found around nearby hot stars? In 148 events from the ASKAP VAST survey we find no significant link: 55 pass within 1.75 parsecs of a hot star closer than 25 parsecs, and chance alone gives 48 (p = 0.13). At most about 23 % of the events could come from such clouds (95 % confidence).**

![Main result](figures/lenses.png)

Sometimes a distant radio source changes in brightness for weeks or months because something invisible, probably a cloud of ionised gas in our Galaxy, passes in front of it. These *extreme scattering events* (ESEs) have been known since 1987, and nobody knows for sure where the clouds are. [Walker et al. 2017](https://arxiv.org/abs/1705.00964) proposed that they surround hot stars, from two rapidly twinkling sources near Vega and Alhakim (Iota Centauri). In 2026 the [VAST survey](https://arxiv.org/abs/2610.37464) published the first large sample of events. This project crosses the two.

## Findings

| Hot stars (types O, B, A) | Events within 1.75 pc | Expected by chance | p | p, corrected for 36 tests |
|---|---|---|---|---|
| **within 25 pc (main test)** | **55 of 148** | **48.0** | **0.13** | single test |
| within 50 pc | 80 | 63.7 | 0.004 | 0.055 to 0.13 |
| within 100 pc | 88 | 75.4 | 0.016 | 0.17 to 0.56 |

- **Most of these events do not come from clouds around the nearest hot stars.** A small share could: if the true share were 10 %, the test would notice it only 5 % of the time; at 20 %, 47 %; at 30 %, 82 %.
- **A weak hint, not a discovery.** Between 25 and 50 pc there are 31 events where chance gives 18.7. That shell was singled out *after* seeing the data.
  - For it: the excess ends beyond 1.75 pc (17 events, 17.3 expected) and does not depend on one star.
  - Against it: nothing between 50 and 100 pc (20 events, 19.6 expected), and the separate, less certain "bronze" events do not confirm it (14, 10.7 expected, p = 0.16).
- **The motion of the stars does not decide.** It gives lenses of 0.4 to 4.5 times the Earth-Sun distance, a possible size, but the speed of the star does not predict how long the event lasts (p = 0.11).
- **A second check** with separate code and another way to choose the comparison sources agrees: 55 events against 51.2 (p = 0.08) within 25 pc, and 31 against 21.2 between 25 and 50 pc.

**What would settle the hint:** a new sample of events, testing only hot stars from 25 to 50 pc and a radius of 1.75 pc.

## How it works

1. **Events:** the 72 "gold" and 76 "silver" events of the VAST paper. The 88 "bronze" ones are used only in secondary tests.
2. **Chance:** 279,494 ordinary sources of the same survey, weighted to look like the events in galactic position, declination, brightness and number of observations.
3. **Stars:** the Hipparcos catalogue, 30 hot stars within 25 pc.
4. **Significance:** the whole set of stars is rotated at random 5,000 times, and 148 comparison sources are drawn 20,000 times. The larger of the two p values counts.

The main test, the samples and the thresholds were written down before crossing any position. Cool stars in place of hot ones give an average excess near zero, as they should.

## Find what you need

| You want | Go to |
|---|---|
| All 36 tests | [`results/tests.csv`](results/tests.csv) |
| Every event near a hot star within 50 pc (a list, not a claim of a link) | [`results/pairs.csv`](results/pairs.csv) |
| The hint under other choices | [`results/robustness.csv`](results/robustness.csv), [`results/leave_one_out.csv`](results/leave_one_out.csv) |
| How often the test would see a real link | [`results/power.csv`](results/power.csv) |

Column names and code comments are partly in Portuguese: `amostra` sample, `ouro`/`prata`/`todas` gold/silver/all, `esperado` expected, `k` events found, `f` share of events, `p_rot` p from rotations, `p_corr_WY` corrected p.

## Reproduce

```bash
pip install numpy scipy pandas pyarrow astropy matplotlib
python code/s0_download.py          # 115 MB
python code/s1_events.py
python code/s2_comparison.py
python code/s3_main_test.py
for i in 0 1 2 3 4 5 6 7 8 9; do python code/s4_secondary.py $i 60; done
for i in 0 1 2; do python code/s5_power.py 25 $i 60; python code/s5_power.py 50 $i 60; done
python code/s6_summary.py
python code/s7_robustness.py
python code/s8_motion.py
python code/s9_leave_one_out.py
python code/figure.py
python code/second_check.py
```

Everything is written to `data/`. Steps 4 and 5 run for a fixed time, so their last digits depend on the computer.

## Limits

- Independent work, not peer reviewed. The events are candidates, from a preprint.
- **The main test is mostly about two stars, Sirius and Altair.** They are so close that 1.75 pc around them is a huge circle on the sky.
- Events gather near the centre of the Galaxy, and the correction for that is coarse. With a more flexible sky model, the 50 pc test weakens to 80 against 67.8 (p = 0.01).
- 70 of the 236 events are not in the public light-curve table. Their brightness was taken from the paper, or set to the median for bronze events.
- The paper used 24,590 comparison sources. Its written cuts, applied to the public table, give about 497,000, so our comparison is not the same. Using only variable sources barely changes the main test (55 against 48.3).
- The limit is for O, B and A stars within 25 pc and clouds up to 1.75 pc, not for plasma lenses in general.

## Earlier work

[Walker et al. 2017](https://arxiv.org/abs/1705.00964) made the proposal. The [VAST paper](https://arxiv.org/abs/2610.37464) compares the events with the Galaxy, hydrogen and galactic arcs, not with stars. An earlier [ASKAP study](https://arxiv.org/abs/2101.06048) found six rapid scintillators in one field that did not fit the proposed origins. We searched arXiv, Zenodo and the web on 31 December 2026 and found no earlier test of this link with a large sample.

## Cite and reuse

See [`CITATION.cff`](CITATION.cff). Please also cite the event sample (arXiv:2610.37464), the comparison sources (VAST Extragalactic DR1, [CSIRO collection 73391](https://data.csiro.au/collection/csiro:73391)) and Hipparcos (ESA 1997). Code under the [MIT licence](LICENSE).
