# Certified two-hole binding on an infinite repulsive Hubbard strip

**Author:** Chance Kremer, Calistra Labs (`contact@calistra.org`)  
**Release:** [v1.0.0 — PDFs, arXiv Source, and Complete Verification Pack](https://github.com/calistra-labs/certified-flatband-cooper-pairing/releases/tag/v1.0.0)  
**License:** MIT (code, scripts, and verification materials)

---

## Overview

This companion repository distributes the complete manuscript, standalone technical supplement, clean-room arXiv LaTeX sources, standalone ISO C11 certificate verifier, exact replay scripts, and verification transcripts for:

> **Certified two-hole binding on an infinite repulsive Hubbard strip**  
> Chance Kremer, Calistra Labs (12 December 2026)

### Main Results

1. **Infinite-strip strict two-hole binding ($U/t = 3/2$, $|t_d|/t \le 73/1000$):**  
   On an infinite chain of four-site Hubbard rings with repulsive on-site interaction $U/t = 3/2$ and inter-ring hopping $|t_d|/t \le 73/1000 = 0.073$, removing a second electron costs strictly less than removing the first:
   $$m_2 - 2m_1 \le -0.001880123007\,t < 0,$$
   with $m_1/t \ge 0.436279296875$ and $m_2/t \le 0.870678470743$. The same strict negative upper bound holds for $\limsup_{L \to \infty} \Delta_{\mathrm{h}}(L)/t$ on periodic strips, and local orbital parities distinguish an infinite-dimensional subspace of dressed pair translates below $2m_1$.
2. **Multi-family weak-hopping thermodynamic-limit certification:**  
   Outward-rounded 212-bit quad-double interval (QDI) proofs certify strict two-hole binding uniformly for all periodic lengths $L \ge 2$ and in the infinite-chain GNS limit across 18 parameter slices (`paper-4bond`, `sym-2bond`, `bridge-1bond`, $U/t \in \{3/2, 2, 5/2, 3, 7/2, 4\}$) and four closed two-dimensional rectangles in $(U/t, t_d/t)$, including exact multi-precision rational endpoint containment.
3. **Half-strength hopping ($U/t = 3/2$, $t_d/t = 1/2$):**  
   Periodic strips of 8, 12, and 16 sites all bind, yet the local ring-singlet removal weight in the two-hole ground manifold drops from $> 97\%$ on 8 and 12 sites to **exactly zero** on 16 sites due to local exchange-parity protection. Positive energy floors are proved for every physical linear removal ($2^{-56}t$) and specified dressed removals (`Reflected-removal.tex`), alongside uninterrupted FP64 open-strip DMRG measurements up to $L = 64$ rings ($\chi = 1024$). Strict infinite-strip binding at $t_d/t = 1/2$ remains explicitly open.

---

## Downloads (Release `v1.0.0`)

All publication artifacts are attached to [Release `v1.0.0`](https://github.com/calistra-labs/certified-flatband-cooper-pairing/releases/tag/v1.0.0) and verified by [`SHA256SUMS.txt`](https://github.com/calistra-labs/certified-flatband-cooper-pairing/releases/download/v1.0.0/SHA256SUMS.txt):

| Artifact | Description |
|---|---|
| `Certified-two-hole-binding-Hubbard-strip.pdf` | Complete 76-page paper with hyperlinked technical supplement (`Full-Paper.pdf`) |
| `Certified-FlatBand-Cooper-Pairing.pdf` | 14-page standalone main article |
| `Supplement.pdf` | 63-page standalone technical supplement |
| `Reflected-removal.pdf` | Companion technical note on uniform one- and two-hole reflected-representation bounds |
| `arxiv-source.tar.gz` | Clean-room verified LaTeX source bundle (`Full-Paper.tex`, 0 warnings/errors) |
| `companion-verification-pack.tar.gz` | Complete verification archive (all `.tex`, `.dat`, scripts, transcripts, `csdp1_c11_verifier.c`, `SHA256SUMS`) |

---

## Repository Structure

- [`paper/`](paper/) — Clean-room LaTeX sources (`Full-Paper.tex`, `Certified-FlatBand-Cooper-Pairing.tex`, `Supplement.tex`, `Reflected-removal.tex`, figures, and `table_flux_curve.dat`).
- [`csdp1_c11_verifier.c`](csdp1_c11_verifier.c) — Zero-dependency standalone ISO C11 verifier (212-bit outward-rounded QDI + BLAKE3-64) for exported `.csdp1` finite matrix archives.
- [`certificates.json`](certificates.json) — Machine-readable summary of finite-size and 20-site binding certificates.
- [`verification/`](verification/) — Verification procedures, replay scripts, CSV records, and complete transcripts:
  - [`verification/GRADED_PAIR.md`](verification/GRADED_PAIR.md) — Charge-at-a-cut and dressed-pair proof derivation and `$3/32$` reserve obstruction audit.
  - [`verification/CHARGE_DRESSINGS.md`](verification/CHARGE_DRESSINGS.md) — Restricted linear and dressed removal energy lower bounds at $t_d/t = 1/2$.
  - [`verification/OPEN_STRIP_RESULTS.md`](verification/OPEN_STRIP_RESULTS.md) — Uninterrupted FP64 open-strip DMRG study ($L = 32, 48, 64$, $\chi = 1024$) with `open_strip_*.csv` and `replay_continuous_strip.pl`.
  - [`verification/END_CHARGE_BINDING.md`](verification/END_CHARGE_BINDING.md) & [`verification/VACUUM_RESPONSE.md`](verification/VACUUM_RESPONSE.md) — Intermediate weak-hopping endpoints ($37/2000$ and $3/80$).
  - [`verification/weak-hopping-replay.md`](verification/weak-hopping-replay.md) & [`verification/FORMATS.md`](verification/FORMATS.md) — Binary archive formats (`CSDP1`, `HUBGMPS2`, `FBDUAL01`) and reviewer replay guide.
  - [`verification/check-weak-hopping-tables.pl`](verification/check-weak-hopping-tables.pl) — Independent exact rational (`Math::BigRat` / `Math::BigInt`) verifier matching every printed cell of Supplement Tables 1–5 against `verification/results/thermodynamic-limit-binding.txt`.
  - [`verification/results/`](verification/results/) — Verbatim proof transcripts (`thermodynamic-limit-binding.txt`, `reflected-removal.txt`, `reflected-charge-and-pair.txt`, `low-energy-charge.txt`, `charge-balance.txt`, `passivity-bootstrap.txt`, `infinite-thresholds.txt`, `native-replay.txt`).

---

## Independent Verification (Zero Proprietary Dependencies)

### 1. Verify Printed Manuscript Tables Against Recorded Transcripts (Exact Rational Arithmetic)

```sh
perl verification/check-weak-hopping-tables.pl \
  verification/results/thermodynamic-limit-binding.txt \
  paper/thermodynamic-limit-theorem.tex
```

Checks all 26 exact rational dyadic ceilings (`+1 ulp` containment), all 18 coupling rows, all 4 closed 2D rectangles, and all 5 standalone C11 matrix archive hexadecimal endpoints to 12 decimal places.

### 2. Build the Standalone ISO C11 `.csdp1` Verifier

Zero external libraries beyond standard C11 `libm`:

```sh
cc -O2 -std=c11 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
  csdp1_c11_verifier.c -lm -o csdp1_c11_verifier
```

Replay any exported Mode-2 `.csdp1` matrix archive (with mandatory fail-closed tamper and boundary claim tests):

```sh
./csdp1_c11_verifier ring_u15.csdp1 --tamper-test --claim-test
```

### 3. Recompile the Complete 76-Page Paper from Source

```sh
cd paper
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error Full-Paper.tex
done
```

### 4. Verify Open-Strip DMRG CSV Logs

```sh
perl verification/analyze_open_strip.pl
```

---

## Citation

See [`CITATION.cff`](CITATION.cff) or cite:

```bibtex
@misc{kremer2026certified,
  author       = {Kremer, Chance},
  title        = {Certified two-hole binding on an infinite repulsive Hubbard strip},
  year         = {2026},
  month        = dec,
  howpublished = {Calistra Labs},
  url          = {https://github.com/calistra-labs/certified-flatband-cooper-pairing}
}
```
