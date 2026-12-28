# Uniform p-adic Separation of Singular Moduli, Truncated Orbit Averages, and Lower Bounds for Primes with Prescribed CM in Reduction

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25656611.svg)](https://doi.org/10.5281/zenodo.25656611)

Paper 5, version 4.1.0, December 29, 2026.

**Sole responsible author** omoriray

The v4.1.0 release candidate uses the [concept DOI](https://doi.org/10.5281/zenodo.25656611).
The [v1.0.0 record](https://doi.org/10.5281/zenodo.25656612) remains available.

**Methodology and AI Assistance Disclosure** appears in
Section 1.1 in both editions. OpenAI and Gemini assisted with mathematical
research, drafting, internal auditing and computational verification.
OpenAI Codex prepared the English editions and ran the checks in Appendix B.
The preprint has undergone internal review. No external peer review is claimed.

- [Public paper](paper/main.pdf) and [standalone LaTeX](paper/main.tex)
- [Journal template](paper/tlms-submission.pdf) and [standalone LaTeX](paper/tlms-submission.tex)

Both editions contain the same mathematics, appendices and bibliography.
The journal template retains commented contact fields for submission.

## Results and limits

- Theorem A gives an unconditional lower bound of order log x / log log x
  for all sufficiently large x, over every number field, for a geometrically
  non-CM elliptic curve and any prescribed imaginary quadratic field.
  It counts ordinary and supersingular places together.
- The prime-conductor remark in Section 1.2 gives a supersingular bound over the rationals
  infinitely often. It assumes positive upper relative density of prime
  conductors whose numerator factors above a fixed cutoff are all good
  supersingular primes. Neither result assumes an approximation conjecture.
  The [companion preprint](https://github.com/OmoriRay/Supersingular-Primes-Quadratic-Splitting)
  [v5.0.0](https://doi.org/10.5281/zenodo.25675135) gives an unconditional supersingular bound at a different rate.
- Theorems B and C cover ordinary and nonintegral centers and uniform
  separation, including primes 2 and 3. Theorem D bounds exceptional
  discriminants for A > 6 and gives local rigidity for A >= 6.
  Section 5 counts exceptional roots in O(1 + log log X) for fixed
  p and a fixed non-CM center of finite local degree when A > 1.
  This order is attained by transcendental centers. For a fixed global
  non-CM algebraic center the count is uniform in p at A = 2, or
  for A > 1 within one CM field, uniformly in that field. Same-D
  uniqueness and local rationality at A = 2 require good primes.
- Theorem E bounds the orbit average after omitting one closest root.
  The bound is O((log p)/p + N^(-1/10000) log(2N)). For D = -4 ell^2
  with ell prime and p = 3 mod 4 distinct from ell, every anchor gives
  at least (12/(p-1) - O(ell^(-1/2))) log p. The prime term has optimal order.
  Corollary 3.4 gives an iterated-logarithm count of exceptional class
  polynomial values. The locally rational closest root remains open
  for general non-CM algebraic centers. See the [G-functions companion
  v4.0.0](https://github.com/OmoriRay/G-Functions-p-adic-Singular-Moduli)
  for special families and full orbit moments.
- Theorem F gives an unconditional O(1 + log* X) bound for order
  discriminants up to X admitting an S-unit value of u = f - alpha
  at a CM point. Here f is a modular function defined over the algebraic
  numbers, alpha is algebraic and u has an interior zero or pole.
  The result includes almost S-units with small normalized valuation
  mass outside S. No genus or congruence assumption is needed.
  For a suitable fixed eta > 0, all but O(pi(T^eta)) discriminants in
  [T, 2T] satisfy the following bound. For each admissible CM value,
  its numerator ideal has a prime divisor of residue characteristic
  greater than T^eta, using 1/u if the chosen interior point is a pole.
  Corollary 4.1 permits eta = 1/1000 for a non-CM zero center beta.
  For rational non-CM beta the exception count is O_beta(T^(3/4000)).
  Rational field norms can lose these primes by cancellation. The
  field-norm conclusion holds for functions without interior poles.
- Theorem G gives local degree and Katz tests, high conductor bounds
  and density-one screening at level zero. Theorem H constructs
  transcendental centers with arbitrary approximation rates in every
  supersingular disc, including at 2 and 3.
- Proposition 5.3 counts O(X^(3/2)) exceptional prime-discriminant pairs
  for each A > 0. It also gives a fixed-prime rational approximation
  criterion and local isogeny propagation with a conjugate return test.

Appendix A gives a second proof of Theorem A using qualitative density
zero, Theorem E and a primitive-ideal estimate for batch heights.
This proof requires no dispersal theorem.
Appendix B describes all six supplementary verification scripts.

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
python -B scripts/verify_v2_upgrades.py
python -B scripts/verify_v3_modular_sunits.py
python -B scripts/verify_v4_local_and_thresholds.py
```

Use [CITATION.cff](CITATION.cff) for citation metadata. See
[LICENSE](LICENSE) for rights and reuse terms. Before archiving, verify that the
record uses the file rights specified in LICENSE.
