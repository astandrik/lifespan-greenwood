# Lifespan bounds from Kaplan–Meier and Greenwood summaries

Software for Anton Standrik, *What can a Kaplan–Meier summary tell us about lifespan?*

[Preprint](https://www.alphaxiv.org/abs/2612.lifespan-greenwood) · [Article DOI](https://doi.org/10.83249/eqyb-4968) · [Software DOI](https://doi.org/10.5281/zenodo.25676749) · [Data sources](DATA.md) · [Authorship and AI disclosure](NOTICE.md)

A Kaplan–Meier area and its uncorrected Greenwood standard error constrain the dates that could have produced a report. Given those two numbers, the cohort size and the number of losses, this calculator returns the complete range of feasible mean lifetimes up to a chosen horizon. It reports whether each endpoint belongs. Closed reporting intervals, last-step support and extrapolation are handled explicitly.

## Quick start

From this directory run

```sh
python3 -B repro/capbounds.py 3 1 5/4 3 --variance 1/6
python3 -B repro/replay.py --manifest
```

The first command considers three subjects, one loss, an area of 5/4 and the squared standard error 1/6, with a cap at day 3. Its exact interval is **(3/4, 11/6] days**. The lower endpoint cannot occur. The upper endpoint is attainable. Use Python 3.9 or newer, with assertions enabled. The basic checks use only the standard library. See [REPRODUCE.md](REPRODUCE.md) for independent R checks, 16 auxiliary Lean declarations, additional tests and the full paper build.

## Using the results

- The area must cover every recorded death. All subjects enter at the same time, deaths precede losses at a tie, and a lost subject is known to live strictly beyond the recorded loss date.
- The full lower calculation enumerates orders and is intended for modest numbers of losses. Use `--upper-only` for a logarithmic upper calculation or `--follow-up` to find the latest possible time shared by observation without loss and integration of the curve.
- The two CITP archives check data reduction and recovery, including an experiment that hides one known event on each of 89 complete plates. Narrower intervals quantify precision of reconstruction. They do not demonstrate life extension, a treatment effect or statistical coverage.

## Credit and citation

Anton Standrik posed the question, led the investigation, personally checked proofs, results, code and figures, and accepts responsibility for the work. OpenAI GPT-6 in Codex and GPT-6.3 Astra in OpenResearch contributed substantially to the mathematics, literature work, implementation, verification, figures, text and AI review. See the [full disclosure](NOTICE.md). There has been no human peer review.

The [MIT license](LICENSE) applies to the original software and its documentation. See [NOTICE.md](NOTICE.md) for the separate status of the manuscript, illustrations and third-party materials. Cite the preprint for the scientific result and [version 1.0.0 of the software](CITATION.cff) for these calculations.
