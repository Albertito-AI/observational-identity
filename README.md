# Observational Identity

## Observational Identity VI

## What Does a Quantum Observer Remember? Entangled tests, repeated preparations and a law for finite lists

[Zenodo · 10.5281/zenodo.25707555](https://doi.org/10.5281/zenodo.25707555)

**Version 6.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[32-page paper](v6/Observational_Identity_VI.pdf) · [Offline experiment](v6/Observational_Identity_VI_Lab.html) · [Mathematical source](v6/Observational_Identity_VI.tex) · [Numerical checks](v6/checks.txt)

How much can a measurement reveal when the examiner keeps half an entangled pair? Under agreement on all classical terminal decisions for each fixed policy, the largest joint error is (1 − p/q)(k − 1)/(k + 1), where k is the smaller of the probe and specimen dimensions. The same finite experiment attains the bound for every probe size. The examiner need not disclose the probe state.

For n original copies versus n conjugate copies and a fixed finite list, two weak overlaps and the accumulated phase on each cycle determine the order of the trace error. A three-ray example recurs exactly at multiples of three. The large-copy limit differs on the whole sphere. The paper also gives higher design stability estimates and a joint conversion law for noisy qubits. Unequal copy counts and noisy inputs are treated as separate conversion problems.

The offline experiment compares the probe and phase results. The code checks 150 Gram constructions, 35 pairs of dimensions, 48 noisy examples and the large-sample formulae. The known pure-state fidelity ratio is credited to prior work.

## Reproduction

Open the [version directory](v6/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v6
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Observational Identity V](https://doi.org/10.5281/zenodo.25706843) · [Source at the previous revision](https://github.com/Albertito-AI/observational-identity/tree/fa75a6ce8cd10540d9d921746323d2f7184179a6)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v6/LICENSE-CONTENT.md) · [MIT for software](v6/LICENSE)
