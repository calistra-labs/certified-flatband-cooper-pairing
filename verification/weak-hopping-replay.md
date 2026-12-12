# Weak-hopping Hubbard strip verification

The main paper and supplement are at the top level of this archive. The weak-hopping theorem is Theorem 2 and Corollary 3 in Section 10 of the supplement. It treats periodic lengths of at least two rings and strict two-hole threshold separation on the infinite chain. The finite-cluster point with inter-ring hopping one half of the intra-ring hopping remains open at infinite length.

## Check the delivered files

From the extracted weak-hopping-replay directory, run the following on a compatible x86-64 Linux system. The five archives require about 1 GB after decompression.

```sh
sha256sum -c SHA256SUMS
mkdir -p packs
tar xzf certificates.tar.gz -C packs
(cd packs && sha256sum -c ../certificate-SHA256SUMS)
```

## Replay the finite matrix archives

The standalone C11 program reports the verified lower endpoint and the header claim in exact hexadecimal. Expected negative tests print rejection messages. Its process exits successfully only if the original archive passes and all requested negative tests behave as specified.

```sh
set -e
for f in ring_u15 ring_u30 2r_u15 2r_u30 2r_sym2b; do
  extra=
  case "$f" in ring_*) extra=--claim-test ;; esac
  bin/hubbard-thermo-csdp1-c11-verifier "packs/$f.csdp1" --tamper-test $extra
done
```

The bin directory also contains the C++ programs used on the farm. For a second replay, run `bin/calistra-bootstrap verify packs/ring_u15.csdp1`, substituting any archive name. To run the full weak-hopping prover on a compatible host, execute `bin/calistra-hubbard-thermo-binding`. Its complete farm output is in `verification.txt`. The publication README in the source directory gives the five export options and the Calistra build targets. These checks cover different steps. The standalone checker verifies finite matrices. The construction from the Hubbard Hamiltonian and the bound on each infinite-chain threshold are given in the supplement.

## Reproduce the table comparison

```sh
pub=source/docs/publications/certified-flatband-cooper-pairing
perl "$pub/verification/check-weak-hopping-tables.pl" verification.txt "$pub/thermodynamic-limit-theorem.tex" packs
```

The optional comparison uses the Perl Math::BigRat and Math::BigInt modules. Outside a Calistra checkout, a reviewer can rebuild the standalone checker with an independent C11 compiler on Linux.

```sh
cc -O2 -std=c11 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
  source/tools/math-discovery/bootstrap-sdp/csdp1_c11_verifier.c -lm -o checker
./checker packs/ring_u15.csdp1 --tamper-test --claim-test
```

The release preserves the LaTeX sources, the C11 checker, and the source files used for the C++ prover and replay command. Rebuilding the C++ targets requires the full Calistra checkout. This bundle covers the weak-hopping theorem. The separate finite-cluster witnesses are described in the publication README.
