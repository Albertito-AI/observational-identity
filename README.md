# Observational Identity

## Observational Identity II · What No Observer Can Decide. Known laws, adaptive experiments and a lifetime budget

[Zenodo · 10.5281/zenodo.25704492](https://doi.org/10.5281/zenodo.25704492)

**Version 2.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[23-page working paper](Observational_Identity_II.pdf) · [Mathematical source](Observational_Identity_II.tex) · [Offline experiment](Observational_Identity_II_Lab.html) · [Numerical results](checks.txt)

Can a person with the law of every observation and unlimited time always decide a binary truth? The paper distinguishes identical experimental laws, finite stopping, stabilising opinions and a measurable verdict on the entire record.

- Theorems 2 and 4 classify learnability under unlimited precision in the stated compact model and the infimum of worst error under a pathwise budget for compact convex mean families.
- [Theorems 6 to 8](Blocks.tex) concern one mark per row of 2^k positions against a blank sheet. Put r_k = h_k² / 2^k for known height h_k. With any fixed positive lifetime precision B, adaptation succeeds exactly when r_k is unbounded. A predetermined plan succeeds exactly when r_k/k is unbounded. The infimum of predetermined worst error is zero exactly when B limsup(r_k/k) ≥ 2 ln 2.
- The last sections treat mixtures of continuous fields and invisible data of a massless wave. Precision is an instrument parameter. A cap alone permits infinitely many readings, arbitrarily small allocations and, in the constructive examples, unbounded gains. These assumptions require a separate defence in any physical application.

## Reproduce the calculations

Download the repository, open the HTML file locally for the interactive illustration, or use Python 3.12 and pdfLaTeX with the packages in [style.tex](style.tex). Run from this directory in a fresh environment.

```sh
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

The original results are in [checks.txt](checks.txt). The build regenerates this file, the vector figures and the paper. Verify the checksums before rebuilding. Typography, PDF metadata and last digits can vary by platform. The calculations test a convex example, conditional Gaussian rotations and a finite elimination design. They also evaluate the critical thinning formula through row 4096. They avoid allocating those vast rows. Numerical examples cannot certify an infinite-dimensional theorem.

## Provenance

Independent mathematical research by Albert Tan Sin Hon on what can be learnt from experiments when the underlying laws are given.

[Observational Identity I, When Are Two Universes the Same?](https://github.com/Albertito-AI/atlas-open-mathematics/blob/815ffa15b68ad63d33f4d86eec7bf4abc398bb58/research/null_cross/v8/When_Are_Two_Universes_the_Same.pdf) was first released as a companion in the [joint deposit](https://doi.org/10.5281/zenodo.25704007). Its [mathematical source](https://github.com/Albertito-AI/atlas-open-mathematics/tree/815ffa15b68ad63d33f4d86eec7bf4abc398bb58/research/null_cross/v8) remains preserved. [Five Spheres](https://github.com/Albertito-AI/five-spheres) has its own publication history.

OpenAI Codex assisted with research, writing, proofs, computation, illustrations and internal adversarial review. Reviewer agents also contributed to construction of the arguments. External peer review and historical priority remain open.

[CC BY 4.0 for text and figures](LICENSE-CONTENT.md) · [MIT for code](LICENSE)
