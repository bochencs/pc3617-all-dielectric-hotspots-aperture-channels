# PC-3617: Subdiffractive Hot-Spot Packing and Orthogonal Power Channels in Bounded-Index Lossless Dielectrics

Complete resolution of all three parts of **PC-3617** ([OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-003617)) for monochromatic lossless nonmagnetic scalar dielectrics with $1 \le \varepsilon_r(x) \le n_{\max}^2$ ($n_{\max} > 1$) at fixed vacuum wavelength $\lambda_0$ and a prescribed open planar aperture of area $A$.

## Main Results (`PROOF.md`)

1. **Finite-Energy Bound Modes (`PROOF.md` §1, `PC3617.lean`):** **Yes.** An infinite concentric dielectric Bragg reflector confines an exact finite-energy dipole eigenmode; using five nested cutoffs and spectral-gap retuning without invoking a common 3D spectral gap, inserting disjoint smooth nested electrostatic shells produces **arbitrarily many** distinct local electric-intensity maxima inside the aperture with local mode volume $V_e(x) = \int \varepsilon_r |E|^2 d^3x / [\varepsilon_r(x)|E(x)|^2]$ below any prescribed subdiffractive target while keeping the all-space stored energy finite and $1 \le \varepsilon_r \le n_{\max}^2$ everywhere.
2. **Leaky Resonances vs. Positive Stored Electric Energy (`PROOF.md` §2):** While all-space energy diverges for outgoing quasinormal modes, in Wang's rounding construction (`hexagonmath.org/pdf/2611.00438v1`) — and in our independent finite leaky-mode construction (§2.2) — the positive stored electric energy on a fixed containing ball remains finite and nonzero, yet its ratio to the magnitude of the reciprocal-residue normalization can be **arbitrarily large even at arbitrarily high quality factor $Q$**.
3. **Orthogonal Power Channels Through a Fixed Aperture (`PROOF.md` §C, `PC3617.lean`):** **No finite uniform bound (and hence no diffraction-scaled area law) holds** under the posted monochromatic power tests when device extent and feature resolution are unrestricted. Fix any open planar disk aperture, vacuum wavelength $\lambda_0$, index ceiling $n_{\max} > 1$, and arbitrarily small tolerance $e > 0$ (e.g. $e = 0.01$ or smaller). For **every** finite dimension $N$, we construct a finite lossless dielectric device with vacuum exterior (and an optional thin vacuum neighborhood of the aperture) such that for **every** power-normalized strictly one-sided incoming wave in an $N$-dimensional complex subspace:
   - more than $1 - e$ of the incident power is delivered to the opposite side,
   - more than $1 - e$ passes through the aperture disk, and
   - less than $e$ absolute normal Poynting flux crosses outside the aperture.

**Explicit scope note:** These counterexamples resolve the posted monochromatic mathematical problem using unrestricted finite device extent and feature resolution at a single frequency; they do not assert exact zero bypass, perfect transmission, broadband operation, or practical manufacturability.

## Verification Artifacts

| File | Role |
|---|---|
| `PROOF.md` | Complete self-contained mathematical proof (§1, §2, §C) |
| `PC3617.lean` | Lean 4.35.0 / Mathlib formalization of 13 supporting modal and channel lemmas (split spectral gap, nested cutoffs, terminal signs, volume transfer, radial weight, complex current algebra, divergence cancellation, quarter-wave stack induction, outgoing load, barrier denominator, passage inequality); compiles with `-DwarningAsError=true` and only standard axioms (`propext`, `Classical.choice`, `Quot.sound`) |
| `verify_pc3617.py` | Self-contained offline Python script (standard library only) testing modal polynomials, 1,024 cutoff chains, 288 pole expansions, 900 complex rational jets, 60 sector sizes, 5 symbolic tail identities, 2,400 quarter-wave stack states, 300 transfer loads, 60 Hankel polynomials, and negative controls |
| `check_lean.sh` | Reproducible Lean 4.35.0 verification entrypoint |
| `outputs/verification_output.txt` | Captured verification outputs from Lean 4.35.0 and `verify_pc3617.py` |
| `trace/session_trace.jsonl` | Redacted 210-event chronological UTC session trajectory |
| `AI_TRAJECTORY.md` | Overview of the AI-assisted derivation and independent verification workflow |
| `SHA256SUMS.txt` | Cryptographic checksums of all package files |

> **Formalization scope note:** Although `PC-3617` carries `has_checker: true` in the index, `PC3617.lean` formalizes thirteen core algebraic, induction, and inequality lemmas rather than a `Challenge.lean`/`Solution.lean` comparator against the full 3D Maxwell analysis. The complete continuum PDE, scattering, and Poynting-flux proofs reside in `PROOF.md`.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc3617.py
shasum -a 256 -c SHA256SUMS.txt
```

## License

Code is released under Apache-2.0 (`LICENSE`); mathematical text and data are made available under CC BY 4.0.
