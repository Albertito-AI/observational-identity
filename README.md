# Observational Identity

## Observational Identity V

## How Many Worlds Must We Compare? Complete tests, analytic rigidity and the limits of classical decisions

[Zenodo · 10.5281/zenodo.25706843](https://doi.org/10.5281/zenodo.25706843)

**Version 5.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[27-page paper](v5/Observational_Identity_V.pdf) · [Offline experiment](v5/Observational_Identity_V_Lab.html) · [Mathematical source](v5/Observational_Identity_V.tex) · [Numerical checks](v5/checks.txt)

How many possible worlds must be checked together before two instruments can replace one another? For any fixed shortlist size, complete agreement on each shortlist permits global simulation error arbitrarily close to one. The paper computes the exact gap for two catalogues of curves. It distinguishes smooth from analytic families and exact from approximate equivalence.

For a d-dimensional quantum output with eigenvalues at least β/d, a controller with p routes imitating one with q routes has sharp worst-case trace error (1 − p/q)(1 − β)(d − 1)/(d + 1) under the stated agreement of all fixed policies on classical decisions. In the conjugate device the extremal lists are characterised by a weighted projective 2-design. The result covers a single final specimen without an entangled reference. It does not classify all possible quantum interactions.

The lab compares both examples. The calculations solve finite linear programmes in each direction, construct the common permutations, and verify the quantum design and channel identities in dimensions two through six.

## Reproduction

Open the [version directory](v5/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v5
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Observational Identity IV](https://doi.org/10.5281/zenodo.25706215) · [Source at the previous revision](https://github.com/Albertito-AI/observational-identity/tree/1cde3af590710879daddf1eb52a5514eef2918eb)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v5/LICENSE-CONTENT.md) · [MIT for software](v5/LICENSE)
