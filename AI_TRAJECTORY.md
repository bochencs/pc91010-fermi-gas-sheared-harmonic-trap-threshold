# AI Derivation and Verification Trajectory (PC-91010)

- **Problem**: OpenPhysics Commons PC-91010 (*When does an ideal Fermi gas prefer a sheared harmonic trap?*)
- **AI models and settings**: GPT-6 series
- **Sanitized trace**: `trace/session_trace.jsonl` (24 events, `2026-12-27T12:25:57.553Z` to `2026-12-27T12:56:55.568Z`)

## Workflow Summary

1. **Thermal-scale toolkit (`TOOLS.md`)**: Developed the sharp Lieb–Thirring/Riesz mean modulus `(T1)–(T2)`, Dirichlet localization `(T3)`, moving-point transport identity `(T4)`, opposite-sign integrability `(T5)`, and complex-time commutator locality `(T6)–(T7)`.
2. **Remote small-perturbation branch (`SMALL.md`)**: Combined Issue #9025's uniform infinitesimal margin `(S1)–(S5)` with a Gaussian-weighted comparison at the first departure radius `(S6)–(S9)`.
3. **Cellular partition and global extension (`CELLS.md`)**: Extracted the quantitative inner coercivity bound `(C7)` from Issue #9919 at $\epsilon = 0.002$, proved the exact cellular transport identity `(C5)` and Fourier gap estimate `(C6)–(C9)`, and closed the exterior comparison `(C10)–(C11)`.
4. **Independent audits and rational checks (`audit/`, `scripts/constants.py`)**: Independently audited `TOOLS.md`, `SMALL.md`, `CELLS.md`, and Issue #9919's Appendix A.1, and verified exact rational intervals for the first crossing of $S(z)/y$ and all exponent margins.
