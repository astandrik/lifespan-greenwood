# Authorship, AI use and rights

Anton Standrik posed the research question and directed the study. He personally checked the proofs, results, code and figures and takes responsibility for the work.

OpenAI GPT-6 in Codex contributed substantially to the formulation of the inverse problem, development and checking of mathematical proofs, literature search, source assessment, analysis design, software and numerical experiments, R checks, Lean formalization, figures, writing and revision. GPT-6.3 Astra in OpenResearch contributed to the interval argument, endpoint tests and examples. A separate GPT-6.3 Astra session read a full manuscript without previous reviews or author code. It supplied the polygon argument and the common intersection used in Appendix A. That session subsequently examined the revisions and independently recalculated the limits and endpoint flags for 766 inputs from supplied aggregates. The AI reader did not perform the raw-data, R or Lean verification. Those checks were run separately. The manuscript has not undergone human peer review.

## License boundaries

The [MIT license](LICENSE) covers the original software, verification routines, formal proof source and software documentation to the extent rights subsist. The manuscript text and original scientific illustrations are separate from the software license. MIT does not relicense third-party publications, observations, fonts or dependencies. Original input files are not bundled. [Data sources and interpretation](DATA.md) describes the accompanying derived summaries.

The plotting helper [orx_figstyle.py](article/figs/orx_figstyle.py) is the unmodified [OpenResearch implementation](https://github.com/alphaXiv/OpenResearch/blob/67fde0c6ce5432fe41e6c44a3d8cf1a64064b5a6/agent-skills/orx-figures/assets/orx_figstyle.py) with its own [MIT notice](article/figs/ORX-LICENSE.txt). Its SHA-256 is `9372d4ebbc32c9fdbb364adf76fdcf2b0708a4c50490fc639f06c9af360a61d9`.
