# Certified two-hole binding on an infinite repulsive Hubbard strip

**Chance Kremer** · Calistra Labs · [contact@calistra.org](mailto:contact@calistra.org)  
12 December 2026 · Preprint v1.0.1

[Read the complete paper (76 pages)](https://github.com/calistra-labs/certified-flatband-cooper-pairing/releases/download/v1.0.1/Certified-two-hole-binding-Hubbard-strip.pdf) · [Zenodo DOI](https://doi.org/10.5281/zenodo.25124466) · [Download the release](https://github.com/calistra-labs/certified-flatband-cooper-pairing/releases/tag/v1.0.1) · [Citation](CITATION.cff)

Version 1.0.1 corrects two signs in Supplement §13.5 and three references to the article. It also spells out the winning-block gaps in §4 and the complementary arc in §12.7. The certified bounds are unchanged.

## What is proved

For an infinite strip of four-site Hubbard rings at $U/t=3/2$ and $|t_d|/t \le 73/1000$, removing a second electron costs at least $0.001880123007t$ less than removing the first. The estimates on the interacting thresholds are

$$
m_1/t \ge 0.436279296875, \qquad m_2/t \le 0.870678470743, \qquad (m_2-2m_1)/t \le -0.001880123007.
$$

The same upper bound holds for the limit superior of the periodic binding differences in units of $t$. Theorem 1 and Corollary 2 in the article give the separation and a spectral-weight bound for a particular dressed pair. The obstruction at $3/32$ limits the positive estimates used in the proof. It does not locate a physical transition.

At $t_d/t=1/2$ periodic systems of 8, 12 and 16 sites bind. A ring-singlet removal has more than 97% of its weight in the ground manifold at 8 and 12 sites and zero at 16 sites. **Strict infinite-strip binding and the unrestricted one-hole gap at this hopping remain open.** The two-hole inequality by itself establishes neither pair transport nor a superconducting phase.

## Finding the evidence

| Question | Paper | Supporting files |
|---|---|---|
| What holds uniformly in length? | Supplement §11, Tables 1–5 | [Table checks](verification/weak-hopping-replay.md) and [recorded output](verification/results/thermodynamic-limit-binding.txt) |
| How does the estimate reach 0.073? | Supplement §12 | [Charge at a cut and the dressed pair](verification/GRADED_PAIR.md), [vacuum response](verification/VACUUM_RESPONSE.md) and [end charge](verification/END_CHARGE_BINDING.md) |
| Which removals have a positive energy floor at half strength? | Supplement §§10, 13 | [Physical and dressed removals](verification/CHARGE_DRESSINGS.md) and [companion note](https://github.com/calistra-labs/certified-flatband-cooper-pairing/releases/download/v1.0.1/Reflected-removal.pdf) |
| What did the open-strip simulations measure? | Supplement §14 | [Continuous FP64 results](verification/OPEN_STRIP_RESULTS.md) at 32, 48 and 64 rings. The choice of initial state affects the result. |
| How are the finite-size certificates organized? | Supplement §§1–8 | [Certificate summary](certificates.json) and [file formats](verification/FORMATS.md) |

## Reproduce the table comparison

From the repository root or the unpacked companion directory, run

```sh
paper=paper
if [ -f Full-Paper.tex ]; then paper=.; fi
perl verification/check-weak-hopping-tables.pl \
  verification/results/thermodynamic-limit-binding.txt \
  "$paper/thermodynamic-limit-theorem.tex"
```

This exact rational comparison checks the 18 rows, four closed rectangles, 26 rounded inputs and five recorded matrix endpoints. It compares tables with the transcript. The original matrices and interval computations are separate steps.

Run `perl verification/check-supplement.pl` to check the six signed identities in §13.5 and the two pole-weight bounds in §4. The script compares both TeX tables with the verifier output and uses exact rational arithmetic to prove the two strict inequalities.

## Build the paper

In a checkout, the TeX sources are in `paper/`. In the source and verification archives, use the directory containing `Full-Paper.tex`. Run pdfLaTeX with TikZ and PGFPlots installed.

```sh
if [ -d paper ]; then cd paper; fi
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error Full-Paper.tex || exit 1
done
```

The complete edition links the article and supplement and shares one bibliography. Standalone builds of `Certified-FlatBand-Cooper-Pairing.tex` and `Supplement.tex` produce 14 and 63 pages respectively.

## What a full numerical replay requires

The [C11 checker](csdp1_c11_verifier.c) tests supplied finite matrix archives. The original five `.csdp1` inputs, large finite-sector witnesses, full DMRG logs and native generation software are outside this release. [The replay guide](verification/weak-hopping-replay.md) distinguishes the steps that use the distributed files from those requiring additional inputs. The archived CSV snapshots include earlier runs. Use §14 and the continuous-run table in the results note for the uninterrupted measurements.

## Version and checksums

The [GitHub release manifest](https://github.com/calistra-labs/certified-flatband-cooper-pairing/releases/download/v1.0.1/SHA256SUMS.txt) covers its six assets. The Zenodo deposit has a separate manifest for its combined PDF, arXiv source and verification pack. The PDF, arXiv source and verification pack are byte-identical across the two sets. Machine names and scratch paths in copied transcripts use portable labels.

Cite the preprint as Kremer, C. (2026). *Certified two-hole binding on an infinite repulsive Hubbard strip* (Version 1.0.1). Zenodo. [https://doi.org/10.5281/zenodo.25124466](https://doi.org/10.5281/zenodo.25124466)

The accompanying software and scripts use the [MIT license](LICENSE).
