# Observational Identity

## Observational Identity III

## When Is a Question Worth Asking? Causal feedback, irreversible measurements and the price of a reply

[Zenodo · 10.5281/zenodo.25705653](https://doi.org/10.5281/zenodo.25705653)

**Version 3.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[27-page paper](v3/Observational_Identity_III.pdf) · [Offline experiment](v3/Observational_Identity_III_Lab.html) · [Mathematical source](v3/Observational_Identity_III.tex) · [Numerical checks](v3/checks.txt)

When is it worth spending part of a signal on learning where to send the rest? The device has two ports, one live, a single destructive sign measurement, known normal noise and an irreversible response to earlier requests.

With a positive energy budget E, terminal gain g, pilot gain a and initial loss ν, one pilot can improve the worst sign error exactly when a² > ν(g²/2 + 1/E) under the specified capacity curve and without a fixed fee. Above this boundary each additional permitted reply helps. Fixed charges truncate the result. The paper also gives a continuous comparison, a bounded continuation interval and an expansion near the threshold uniform in the number of replies.

The observation model specifies the energy units, causal interface and damage. It provides no universal thermodynamic limit on observation.

## Reproduction

Open the [version directory](v3/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v3
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Observational Identity II · Version 2.0](https://doi.org/10.5281/zenodo.25704492) · [Original source tree](https://github.com/Albertito-AI/observational-identity/tree/30f4f3e85f6214ee6dd5e1e91b2674457726d869)

OpenAI Codex assisted with research, derivations, writing, illustrations, code and internal adversarial review. This working paper has not been independently peer reviewed. No historical priority is asserted.

[CC BY 4.0 for text and figures](LICENSE-CONTENT.md) · [MIT for code](LICENSE)

