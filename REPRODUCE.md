# Reproducing the KM and Greenwood audit

[Overview](README.md) · [Source material](DATA.md) · [Authorship and rights](NOTICE.md)

Run from the directory containing this document. The core checks require Python 3.9 or newer and the standard library. The default checks were tested on Python 3.9.6 and the extended suite on CPython 3.14.7, with assertions enabled. No script fetches data or installs a dependency. Only supply trusted local executables and the specified source files. The bundle contains the public calculation and its reference outputs.

## Exact calculator

```sh
python3 -B repro/capbounds.py 3 1 5/4 3 --variance 1/6
python3 -B repro/capbounds.py 3 1 1 4 --mean-high 11/10 --variance 1/8 --error-high 1/4
python3 -B repro/capbounds.py 2 1 1 1 --variance 1/8 --extension
python3 -B repro/capbounds.py 4 1 1 1 --variance 2/9 --upper-only
python3 -B repro/capbounds.py 3 2 1 1/3 --variance 2/9 --follow-up
python3 -B repro/capbounds.py 3 2 3/4 1 --mean-high 5/4 --variance 1/6 --observed-total 2
```

The four arguments are cohort size N, number of right censorings c, area m and cap H. Use one of `--variance` for v or `--se` for s, where v = s² is the uncorrected Greenwood variance of the same area. A high endpoint uses the same units as its lower endpoint. Inputs are fractions, integers or decimal strings. The default requires observation supporting the last positive step. The alternative permits extension. Read the observation assumptions in Section 1, including strict right censoring and the order of ties.

| Command | Result |
|---|---|
| 1 | Mean per original subject in (3/4, 11/6]. |
| 2 | Mean in (1/2, 31/15]. Its lower infimum occurs between corners. |
| 3 | Mean in (1/2, 3/4]. With support the set is the point 3/4. |
| 4 | Upper limit 3/4, unattained. |
| 5 | The supremum of the earlier of the first loss and the end of integration is 1/3. It cannot be reached. |
| 6 | A total of 2 is possible with no prior losses and the stop at or beyond day 1. One designated early death works. |

The mean calculator returns exact radicals and explicit inclusion flags. Use `--upper-only` for its logarithmic upper calculation. The default lower search rejects more than 150000 orders before enumeration. Raising `--limit` may be expensive. The `--follow-up` query requires at least one loss and one death. It does not need word enumeration. The `--observed-total` query takes a **total**, uses at most three candidate integer indices and assumes at least one loss. It tests two conditions simultaneously, covering H and absence of earlier losses. Neither extra query uses a model of how censoring arises.

## Built-in reproduction

```sh
python3 -B repro/replay.py --manifest
python3 -B repro/replay.py --manifest --extended
```

Before computation, the runner checks for 39 required reference files including [plate statistics](article/tables/plate_stats.json). The first command uses included aggregates. The second adds the full comparison of pooled and scalar cuts through N = 12. The runner writes to a temporary directory. Expect `PASS all selected checks`. Omit `--manifest` for development runs after changing the package.

| Modules | Evidence and limits |
|---|---|
| [Base calculation](repro/greenwood.py), [endpoints](repro/endpoints.py), [rounding](repro/rounding.py) | Right censoring, tail energies, ordered blocks, packing, interval flags and closed report boxes. A returned limiting order need not itself attain the infimum. |
| [Small-case optimizer](repro/crosscheck.py) | [714 feasible fixed-report cases and 2,711 upper queries](validation/crosscheck.json). Includes an alternative suffix test and linear-constraint vertices. |
| [Box vertices](repro/box_vertices.py) | [1,704 infima and 3,744 upper threshold checks](validation/box_vertices.json). Upper tests vary the mean in a polytope for every word. Lower tests project vertices of the squared-gap domain, then enumerate faces. They reuse rational primitives and the face solver. |
| [Forward histories](repro/histories.py), [run compression](repro/runcheck.py) | [791 histories](validation/histories.json) and [50,012 combinations](validation/runs_extended.json). The two cut implementations share their final pooling step. |
| [Factor](repro/constant.py), [second order](repro/second_order.py) | [8,178 risk sets](validation/constant.json) and [2,095,572 words](validation/second_order.json). The second count only covers at least three deaths and one loss. |
| [Observation test](repro/observed.py), [lower decision](repro/boundary_test.py) | [5,928 compatible inputs](validation/boundary_test.json) and 2,624 further specified totals. The short test also returns a valid prefix size in each positive case. |
| [Observation ceiling](repro/followup.py), [simplex check](repro/horizon_test.py) | [4,717 fixed-variance and 2,389 interval checks](validation/horizon_test.json) from a separate cut-simplex calculation. |
| [Small examples](repro/examples.py) | [Three subjects](validation/three.csv), [orders](validation/words.csv), [loss dates](validation/loss_dates.csv), [ratios at 7/12](validation/ratios.csv) and [count factors](validation/constant.csv). |
| [Threshold and chord checks](repro/checkdata.py) | [All 766 pairs of limits and inclusion flags](validation/checkdata.json), including 178 masked outcomes and four conditional KM inputs. The second implementation has no import from the optimizer. It verifies candidate results under the same model, using the same mathematical principle as pooling. It also rejects 24 small perturbations. |
| [Rounding](repro/reporting.py), [tables](repro/tables.py), [additional inputs](repro/report_table.py) | Tables use rational enclosures. [Plate statistics](article/tables/plate_stats.json), [masking statistics](validation/masking.json), [example of a jump](validation/follow_curve.csv), [conditional ceilings](validation/conditional_q.json). All four figures are generated by [draw.py](article/figs/draw.py). |

## Reproduce from the original sources

The following three files remain with their providers. The programs check SHA-256 before processing them.

1. [Automated CITP file](https://citpaging.org/portal/intervention/ALM_NP1_PG_RVL) · [CSV](https://citpaging.org/static/downloads/by_dataset/citp_dataset_ALM_NP1_PG_RVL.csv) · [Banse et al.](https://doi.org/10.1007/s11357-019-00108-9). SHA-256 `434498be99c454f2aaee9cd17448af0faa3affa515762f69f7e9b03e50c9731f`.
2. [Manual CITP baseline](https://citpaging.org/portal/intervention/NatureComm_manual_baseline) · [CSV](https://citpaging.org/static/downloads/by_dataset/citp_dataset_NatureComm_manual_baseline.csv) · [Lucanic et al.](https://doi.org/10.1038/ncomms14256). SHA-256 `7029ba7ddbd9ccc48b1c777c8000d02b8232aeeb77cd13dae2c3452fa7c0575b`.
3. [Markovich et al.](https://doi.org/10.14814/phy2.71265) · [Supplementary Table 1, DOCX](https://pmc-oa-opendata.s3.amazonaws.com/PMC13894032.1/PHY2-14-e71265-s002.docx). SHA-256 `590050634e07ec2d6ed405af8eeae6c6702686c129b0e38a5e1133ee823962e4`.

```sh
python3 -B repro/replay.py --manifest --extended \
  --citp citp_dataset_ALM_NP1_PG_RVL.csv \
  --manual citp_dataset_NatureComm_manual_baseline.csv \
  --source PHY2-14-e71265-s002.docx --rscript Rscript
```

The automated and published-table inputs may be supplied separately. The manual test requires both CSVs for disjointness checks. Optional R checks require the automated CSV and, for the masked subset, the manual CSV. Tested with R 4.6.2, including `tools::sha256sum`, and survival 3.8-12.

- [Plate script](repro/plates.py) recomputes [plate summaries](validation/plates.csv). The grouping key is plate_id. Event ages are DeathAge in days. The exact endpoints are a minus the square root of b using columns radical_a and radical_b for the lower endpoint and upper_a and upper_b for the upper. Read the inclusion columns as separate data.
- [Masking script](repro/masking.py) implements the [frozen design](audit/MASK-PLAN.md). [Selection counts](validation/selection.json) give disjoint exclusion reasons in order. Of 740 plates, 651 had pre-existing losses, leaving 89 plates with 3,143 recorded deaths. No further plate was excluded. The selected death is hidden when forming the report. The [outputs](validation/masking.csv) use the same radical representation with left and right prefixes. Additional checks on missing calendar fields are [post hoc](repro/calendar_check.py). See the [sensitivity result](validation/calendar.json).
- [Independent R calculation](repro/independent.R) and [masking replication](repro/withheld.R) check areas, variances, observed-date limits, first loss and known means. [First log](validation/r.txt) and [second log](validation/r_mask.txt). The maximum Q field in the CSV is printed to eight places. Its R check compares to that printed value.
- [Extraction](repro/summary_rows.py) uses rows 12, 16, 32, 36 counting header rows in the DOCX. [Scenarios](validation/summary.json) are hypothetical. The source's scoring interval, exclusions and SEM convention do not establish the observation model.

## Optional formal and rendering checks

```sh
python3 -B repro/replay.py --sdk /path/to/lean-4.37.1
python3 -B repro/replay.py --figures python3 --tectonic tectonic
```

With a local Lean 4.37.1 SDK, the [audit](repro/lean_audit.py) compiles three modules and checks [16 supplied signatures](repro/formal/Contracts.lean) with their axiom inventories. It then runs fresh, targeted kernel replays of [OrderKernels](repro/formal/OrderKernels.lean), [BlockSlide](repro/formal/BlockSlide.lean) and [Exchange](repro/formal/Exchange.lean). See [output](validation/lean.txt). These statements cover rational algebra only. They do not certify the complete theorems, data provenance or software.

Figure byte comparison requires matching fonts and the rendering stack used here, Python 3.13.18, Matplotlib 3.11.2 and NumPy 2.4.6 on macOS. The [style helper](article/figs/orx_figstyle.py) is from [OpenResearch](https://github.com/alphaXiv/OpenResearch/blob/67fde0c6ce5432fe41e6c44a3d8cf1a64064b5a6/agent-skills/orx-figures/assets/orx_figstyle.py) and retains its [MIT license](article/figs/ORX-LICENSE.txt) for that file. Vector PDFs are included so no plotting runtime is needed to build the paper.

The [manuscript](article/paper.tex) uses Tectonic 0.17.0 with an already populated local bundle. The build check uses the local cache and prints a digest. The archived build produced SHA-256 `feeb31606450b31f251aacc3edc350645fac19e7481127c7dea91b690c0d00ab`. Other installations can differ in fonts or PDF metadata. To keep a local build, run

```sh
mkdir -p local-build
(cd article && SOURCE_DATE_EPOCH=1798347840 tectonic --untrusted --only-cached --keep-logs -o ../local-build paper.tex)
```

The [notice](NOTICE.md) explains the scope of the software license and discloses human and AI contributions.
