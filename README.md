# PC-91010: The Unrestricted High-Temperature Threshold for a Sheared Harmonic Trap

Complete global solution to OpenPhysics Commons problem **PC-91010** (*When does an ideal Fermi gas prefer a sheared harmonic trap?*), resolving the unrestricted threshold over all real even Schwartz displacements with $\|c'\|_\infty < 1$ without any support cutoff.

## Main Result

For every real even Schwartz displacement $c$ with $\|c'\|_\infty < 1$, define the isochronous sheared potential $V_c(X + c(X)) = X^2/2$, Hamiltonian $H_c = -\partial_x^2/2 + V_c(x)$ on $\mathbb{R}$, and grand potential
$$\Omega_{\beta, z}(c) = -\beta^{-1}\operatorname{Tr}\log\!\big(1 + z e^{-\beta H_c}\big).$$
Let $z_*$ be the first positive zero of $S(z) = \frac{1}{\sqrt{\pi}}\int_0^\infty \frac{z e^{-v}(1 - z e^{-v})}{(1 + z e^{-v})^3}\frac{dv}{\sqrt{v}}$, and set $a_* = \sqrt{5/8}$.

**Theorem (`PROOF.md`; `paper.pdf`)**: For every fixed $a < a_*$, there exists $\beta_a > 0$ such that whenever $0 < \beta < \beta_a$ and $0 < z \le z_* e^{a\beta}$,
$$\Omega_{\beta, z}(c) > \Omega_{\beta, z}(0)$$
for every nonzero real even Schwartz displacement $c$ with $\|c'\|_\infty < 1$—with no support restriction, no derivative bound beyond $\|c'\|_\infty < 1$, and no uniform margin below slope one. Combined with the matching upper bound from the Gaussian direction $\exp(-\sqrt{5/2}\,X^2)$ in Issue #9025 (§7), this establishes the exact unrestricted high-temperature threshold
$$z_G(\beta) = \inf\{z > 0 : \exists c,\ \Omega_{\beta, z}(c) < \Omega_{\beta, z}(0)\} = z_*\big(1 + \sqrt{5/8}\,\beta + o(\beta)\big).$$

## Proof Overview

This work removes the compact-support restriction $R \le C\beta^{-1/2+\epsilon}$ of Issue #9919 (`#9919`, Yohtaro Soga) and proves the unrestricted theorem across all admissible shears:

1. **Thermal-scale tools (`TOOLS.md`, Part II)**: Sharp Lieb–Thirring/Riesz mean modulus `(T1)–(T2)`, Dirichlet localization `(T3)`, moving-point transport identity `(T4)`, opposite-sign exterior integrability `(T5)`, and complex-time commutator locality `(T6)–(T7)`.
2. **Arbitrarily remote small perturbations (`SMALL.md`, Part III)**: Uniform margin from Issue #9025 `(S1)–(S5)` plus a Gaussian-weighted comparison `(S6)–(S9)` covering shears whose first departure from $d(X) = h^{20}(1+|X|)^{-20}$ occurs at an arbitrarily large radius $L > A = 1000\sqrt{\log(1/h)}$.
3. **Cellular partition, inner coercivity, and exterior comparison (`CELLS.md`, Part IV)**: Derives the exact quantitative inner estimate `(C7)` from Issue #9919 at $\epsilon = 0.002$ (independently audited line-by-line in `audit/GLOBAL_REVIEW.md` §3), combines the exact shear-transport identity `(C5)` with Fourier gap control `(C6)–(C9)`, and establishes the exterior comparison `(C10)–(C11)` ruling out nonpositive grand-potential differences globally.

## Verification

A pure Python 3 standard-library script (`scripts/constants.py`) verifies exact rational interval enclosures for the first simple crossing of $S(z)/y$ at $z = 3$ and $z = 4$ (degree 63 with explicit positive-tail bound) and checks all scale/exponent inequalities used in `SMALL.md` and `CELLS.md`:

```bash
python3 scripts/constants.py
```

Observed output:
```text
z 3 interval for S(z)/y 0.0012942065433175643 0.0012942469060768969
z 4 interval for S(z)/y -0.02885840772878259 -0.028855269177914894
threshold and scale comparisons verified
```

## Repository Contents

- `paper.pdf` / `paper/main.tex` — Complete compiled self-contained manuscript (Parts I–IV).
- `PROOF.md` — Main unrestricted threshold theorem and proof assembly.
- `TOOLS.md` — Thermal-scale Riesz mean, heat-trace localization, transport, and complex-time locality estimates `(T1)–(T7)`.
- `SMALL.md` — Treatment of globally small and arbitrarily remote perturbations `(S1)–(S9)`.
- `CELLS.md` — Cellular partition, inner-window coercivity `(C7)`, and exterior comparison `(C1)–(C11)`.
- `scripts/constants.py` — Exact rational verification of crossing signs and exponent margins.
- `audit/GLOBAL_REVIEW.md` & `audit/TOOLS_REVIEW.md` — Independent step-by-step audits (including line-by-line verification of Issue #9919's Appendix A.1 and an analytic proof of the simple crossing).
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl` — Sanitized AI derivation and verification trace.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and SHA-256 manifest.
