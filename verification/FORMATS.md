# Witness formats

All multibyte fields below use little endian. The sizes describe the 20-site runs.

## Fixed-spin matrix-product state

After the eight ASCII bytes `HUBGMPS2` come three unsigned 32-bit words giving the spatial site count, up-particle count, and down-particle count. For each of the 41 bonds, a 32-bit rank precedes that many 32-bit charges. The charge label is 65 times the up count plus the down count. Bond zero has one vacuum entry and the last bond has one target-charge entry.

Each of the 40 spin-mode cores has an offset table of length two times its right rank plus one. Each offset is a 32-bit entry count. The last offset gives the number of sparse entries. Each entry contains a 32-bit left index and a signed 32-bit numerator with implicit denominator 2^22. Columns are ordered by occupation and right index. The checker validates offsets, index order, charge increments and the enclosed positive norm. Hopping numerators, the common denominator and the on-site numerator come from the requested physical model.

## Compact odd-sector dual

`FBDUAL01` occupies eight bytes and is followed by the 32-byte BLAKE3 digest of the entire expanded certificate. The next 72 bytes reproduce the original 56-byte CSDP1 header and four metadata words for equality count, block count, orbital count and total particle count. Each equality multiplier then occupies 32 bytes, followed by one 32-byte shift per positive-semidefinite block. Each such number contains four binary64 components in the production quad-double order.

The checker builds the objective, equality arrays, matrix indices and trace bounds from the specified physical model. It uses the recorded multipliers and shifts to expand a complete original object. Both its original header and full digest must agree. The outward verifier then computes the lower bound and the physical objective guard is subtracted. The generator does not need to reproduce a unique dual. Different valid duals can give different rigorous ceilings.

## Sixteen-site proof

A trial starts with the ASCII line `FB4INT1 N mask dimension` followed by a newline. Each signed little-endian 32-bit amplitude corresponds to one determinant. Order down-spin bit masks numerically, then compatible up-spin masks numerically. All three distributed states use mask 255.

Four compact FBDUAL01 files use U/t=3/2, t_d/t=1/2 and zero twist. The native replay takes the particle count and a field in units of 1/64 coupled to the count of odd protected orbitals. The complete BLAKE3 digest binds the regenerated model to both inputs. Each expanded certificate occupies 4,210,555,208 bytes.

The regenerated FBCHEB01 file contains eight magic bytes followed by five signed 32-bit fields giving the population tag plus mask, dimension, sparse entry count, frame rank and squared column scale. The tags are 0 for N=15, 256 for N=14 and 512 for N=16. The CSR row offsets and column indices are signed 32-bit integers and the entries of 4H are signed 8-bit integers. Each frame column records its 32-bit nonzero count, that many 32-bit determinant indices and that many signed 32-bit entries in units of 2^-28. Each result panel covers up to 32 consecutive columns. Its squared terminal bound is printed as high and low words of an unsigned 128-bit integer. The supplement defines the normalization and the final exact comparison. The full `--paper-four` replay constructs each panel from its regenerated frame. It accumulates high and low words in a native arbitrary-precision integer, takes ceiling integer square roots, and checks the Chebyshev inequality by cross multiplication. Every frame column must occur once at the registered degree.

For a separately saved panel file, `--check-strip-panels 15 255 -328 25 panels-15-255.txt` evaluates the same inequality with cut −328/25. Its inputs are the recorded panel sums. The full replay also verifies their Hamiltonian, frame and recurrence.

## Independent small-cluster proof

The small verifier regenerates its own Gram factors and integer trial vectors. The printed integer floor, rational quotients and residual margins are reference outputs. A negative bound is accepted only after regeneration succeeds, the Gram residual is strictly diagonally dominant and the upper endpoint from exact rational arithmetic lies below the published ceiling.
