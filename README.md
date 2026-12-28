# Observational Identity

## Observational Identity IV

## The Geometry of the Unknowable. Local sensitivity, global identification and the cost of feedback

[Zenodo · 10.5281/zenodo.25706215](https://doi.org/10.5281/zenodo.25706215)

**Version 4.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[29-page paper](v4/Observational_Identity_IV.pdf) · [Offline experiment](v4/Observational_Identity_IV_Lab.html) · [Mathematical source](v4/Observational_Identity_IV.tex) · [Numerical checks](v4/checks.txt)

Two controllers may induce exactly the same Hellinger distances for every pair of possible worlds yet differ sharply in their ability to reproduce a record. With two rounds and p of q possible command sequences available per seed, the supremal least worst-case total variation error is 1 − p/q. The equality is a supremum over a family with growing finite alphabets. The construction needs just one real analytic parameter.

The paper also derives a sharp loss of distance under restrictions on feedback, exhibits a locally best sensor that misses entire turns of a clock, and solves the uniform allocation problem for a separate Gaussian detector array. All costs and admissible controls are model assumptions.

The lab compares the sharp supremum to a finite block lower bound and the exact discrepancy of a separate shifted binary experiment. The archive includes a small linear programme, orthogonal block and mixture checks, and the geometric and allocation plots.

## Reproduction

Open the [version directory](v4/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v4
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Observational Identity III](https://doi.org/10.5281/zenodo.25705653) · [Source at the previous revision](https://github.com/Albertito-AI/observational-identity/tree/83e10bf33ac81b0367d05c66ea10b5a188ea1314)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v4/LICENSE-CONTENT.md) · [MIT for software](v4/LICENSE)
