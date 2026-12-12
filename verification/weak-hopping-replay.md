# Verification guide for the Hubbard strip preprint

## Checks that use only this release

Run the following commands from the root of the GitHub checkout or the extracted companion pack. Perl uses the core Math::BigInt and Math::BigRat modules.

```sh
paper=paper
if [ -f Full-Paper.tex ]; then paper=.; fi
perl verification/check-weak-hopping-tables.pl \
  verification/results/thermodynamic-limit-binding.txt \
  "$paper/thermodynamic-limit-theorem.tex"
```

A successful run confirms all 26 dyadic ceilings, the 18 fixed-coupling rows, the four closed rectangles and the five finite matrix endpoints in Tables 1–5 of Supplement §11. It checks exact rational containment, including the predecessor of each chosen binary64 endpoint. The script also compares the printed cells with the original output. It does not regenerate the output.

To check the deposited companion pack, run `sha256sum -c SHA256SUMS` from its root. The separate `SHA256SUMS.txt` beside the downloaded files checks the outer files.

## Checks that require matrix archives

Build the standalone matrix verifier from the supplied C source with an ISO C11 compiler and the standard math library.

Use the flags `-O2 -std=c11 -fno-fast-math -ffp-contract=off`, link `-lm` and name the executable `csdp1_c11_verifier`.

For a new matrix replay, supply the five original binary inputs under `packs/`. These files are outside the public package. When they are available, use the following commands in the same shell as the table comparison.

```sh
set -e
for f in ring_u15 ring_u30 2r_u15 2r_u30 2r_sym2b; do
  extra=
  case "$f" in ring_*) extra=--claim-test ;; esac
  ./csdp1_c11_verifier "packs/$f.csdp1" --tamper-test $extra
done
perl verification/check-weak-hopping-tables.pl \
  verification/results/thermodynamic-limit-binding.txt \
  "$paper/thermodynamic-limit-theorem.tex" packs
```

The negative tests require the verifier to reject a corrupted diagonal. On the two ring inputs, the claim test also checks the adjacent binary64 values and rejects nonfinite claims. This verifier covers the supplied finite matrices. The Hamiltonian construction, the projector estimates, the additional checks for the 0.073 endpoint in §12 and the passage to infinite length involve other steps.

## Open-strip data and raw logs

Read [the open-strip results](OPEN_STRIP_RESULTS.md) for the continuous runs in §14. The CSV files provide diagnostics from the earlier runs. Full raw trajectories are outside this package. With the two original continuous-run logs, the commands are

```sh
perl verification/replay_continuous_strip.pl middle.out long.out
perl verification/analyze_open_strip.pl --summary middle.out long.out
```

The first command checks the compact end-of-batch measurements. The second reads the OBC_Q records in the full logs. A finite-size variational difference has no certified sign for its error.
