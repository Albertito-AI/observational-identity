# Observational Identity

## Observational Identity VII

## What Can an Infinite Record Reveal? Quantum copies on a schedule and the cost of choosing when to look

[Zenodo · 10.5281/zenodo.25708596](https://doi.org/10.5281/zenodo.25708596)

**Version 7.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[30-page paper](v7/Observational_Identity_VII.pdf) · [Offline experiment](v7/Observational_Identity_VII_Lab.html) · [Mathematical source](v7/Observational_Identity_VII.tex) · [Numerical checks](v7/checks.txt)

Four identical qubits arrive, one per date. The machine owes four approximate conjugates. With one final deadline the optimal probability of passing every test is 5/9. With daily deadlines and sufficient memory it is 128/315. With no persistent memory and daily deadlines it is (2/3)⁴. Theorem 3 on page 7 treats a general schedule. The single-date benchmark and the underlying cloning isometry are credited to earlier work.

In a separate binary experiment, a reading of strength a costs a tanh(a) in information units. For a fixed target variation strictly between zero and the Gaussian limit, the minimum number of states grows in proportion, up to factors, to the inverse strength cap under a mean allowance and its cube under an absolute ceiling. This comparison counts all persistent states of a time-homogeneous controller, including its clock. It makes no conversion into joules.

The offline experiment varies the schedule and the budget. Checks include 300 prefix density matrices, eight rank tests, 48 mean-budget chains and 160 acyclic controllers. A finite-step example in the paper shows why an asymptotic gain need not be visible in a particular trial.

## Register of results and editions

[Read the register](v7/Observational_Identity_VII_Register.pdf) · [Edition index with file digests](v7/Observational_Identity_VII_Register.csv)

The register names selected results for reference, gives page numbers and assumptions, and identifies earlier editions by revision and digest. In the last row of the index, use the accompanying Zenodo edition for the version DOI. Cite the paper and theorem directly. Descriptive names are proposed for this series. The record documents publication and leaves questions of priority open.

## Reproduction

Open the [version directory](v7/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v7
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Observational Identity VI](https://doi.org/10.5281/zenodo.25707555) · [Source at the previous revision](https://github.com/Albertito-AI/observational-identity/tree/389b9ba02f9c477cbb786b072a6ad6ada655d91e)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v7/LICENSE-CONTENT.md) · [MIT for software](v7/LICENSE)
