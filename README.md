# Uniform p-adic Separation of Singular Moduli, Truncated Orbit Averages, and Lower Bounds for Primes with Prescribed CM in Reduction

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25656611.svg)](https://doi.org/10.5281/zenodo.25656611)

Paper 5, version 1.0.0, December 26, 2026. Concept DOI: `10.5281/zenodo.25656611` (v1.0.0: `10.5281/zenodo.25656612`).

**Sole responsible author** omoriray

**Methodology and AI Assistance Disclosure** appears immediately after
Section 1.1 in both editions. OpenAI and Gemini assisted with mathematical
research, drafting, internal auditing and computational verification.
OpenAI Codex prepared the English editions and ran the checks in Appendix B.
The preprint has undergone internal review. No external peer review is claimed.

- [Public paper](paper/main.pdf) and [standalone LaTeX](paper/main.tex)
- [Journal template](paper/tlms-submission.pdf) and [standalone LaTeX](paper/tlms-submission.tex)

Both editions contain the same mathematics, appendices and bibliography.
The journal edition is a template. Before submission, replace
`[Human Author(s)]` and the PDF author, complete the address and email,
verify the proofs and sources, and confirm the disclosure, including
tool versions and contributions, against the project records.
Include the disclosure and its location in the submission form.

## Results and limits

Theorems A through C treat ordinary centers, two-point separation and
sparsity of exceptional discriminants. Theorem D counts good reduction
primes for a prescribed imaginary quadratic field under the stated
curve and field hypotheses. D1 requires positive upper relative density
of prime conductors whose numerator factors are all supersingular for
the twist. D2 and D3 count both reduction types unconditionally.
Theorem E bounds the average proximity after omission of one closest
root, uniformly in the prime and the integral center. Its constant is
ineffective. The locally rational closest root for a general non-CM
algebraic center remains open.

Appendix A gives an alternative batch argument using primitive ideals.
Appendix B describes finite computational checks. No conjectural
approximation estimate enters the proofs.

## Reproduce

Use Tectonic (tested with 0.17.0), Node.js 20 or newer and Python 3.11
or newer with assertions enabled. No npm or pip packages are required.
Run from the repository root. On Windows with no default Fontconfig
file, first run this in PowerShell to use the bundled TeX fonts.

```powershell
$env:FONTCONFIG_FILE = (Resolve-Path .github/fonts.conf).Path
```

```sh
tectonic --keep-logs paper/main.tex
tectonic --keep-logs paper/tlms-submission.tex
node scripts/ascii-pdf.mjs
node .github/check.mjs
```

Tectonic produces binary PDF streams. The third command wraps those
streams in the standard PDF ASCIIHexDecode filter and rebuilds the
cross-reference offsets for the xdvipdfmx PDF 1.5 output. Both PDFs
are distributed in this form. Repeat that step after compiling.
The last command checks ASCII bytes, titles, authors, versions, edition
sync, labels, references and bibliography coverage. In a Git checkout,
CI adds `--compare-head` to compare the rebuilt PDF page commands with
the committed copies. Both modes run these programs.

```sh
python -B scripts/verify_cm_separation.py
python -B scripts/verify_round2b.py
python -B scripts/verify_round3_audit.py
```

Use [CITATION.cff](CITATION.cff) for citation metadata. See
[LICENSE](LICENSE) for rights and reuse terms. Before archiving, verify that the
record uses the file rights specified in LICENSE.
