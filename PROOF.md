# Three-coset obstruction for a 23-element difference basis in the group of order 242

**Verdict: PASS.** Every hypothetical difference basis of size 23 for the
dihedral group of order 242 must have each component supported on at
least four residue classes modulo 11. The part independently established
here is the exclusion of exactly three classes. Support sizes one and
two follow using earlier results explicitly cited below. The unrestricted
minimum remains either 23 or 24. This is an internal separate-agent
review, not external acceptance or proof of absolute priority.

## Mathematical reduction and complete projected search

In the convention \(r^a,r^bs\) for rotations and reflections, the
necessary and sufficient cyclic conditions for the exponent sets are
\(A+B=\mathbb Z_{121}\) and
\((A-A)\cup(B-B)=\mathbb Z_{121}\). Using the other convention
\(sr^b\) negates an exponent set; it does not change its support size.
These conditions are symmetric and invariant under translating A and B
independently and multiplying both by any common unit modulo 121.
With total size 23 and product at least 121, either component has size
\(a\in\{9,10,11,12,13,14\}\), and the other has \(b=23-a\).

Reduce modulo 11. Write x_i, y_j for the number of elements in each
residue; their entries are nonnegative integers at most 11. If the
first component occupies three residue classes, the mixed-cover
condition imposes the cyclic convolution equation
\(x*y=11\mathbf 1+\rho\), where \(\rho\ge0\) and
\(\sum_k\rho_k=ab-121\).
Common unit multiplication and translation of A permit affine
normalization of x; every nonzero unit modulo 11 lifts to a unit
modulo 121. After x is chosen, an independent translation of B permits
cyclic rotation of \(\rho\), so the two normalizations do not conflict.
This covers all cases even when the canonical form has extra symmetry.

The principal verifier enumerates all x and all cyclic representatives
of \(\rho\), then solves the cyclic linear system modulo a sufficiently
large prime. Its invertible-prime existence argument is valid: the
circulant has nonzero determinant over \(\mathbb Q\), since a nonzero
degree-at-most-10 polynomial supported on exactly three positions
cannot be divisible by the degree-ten cyclotomic polynomial
\(1+\cdots+X^{10}\); its value at 1 is nonzero. The determinant magnitude
is at most \(14^{11}\) by Hadamard's inequality. The product of tested
primes exceeds this, so some prime does not divide the determinant.
Every prime exceeds 11, making a valid coefficient y_i unique in
its required integer interval. Checking the original integer equation
excludes modular false positives. The array arithmetic intermediates
are small, far below signed 64-bit capacity.

The independent audit instead starts by sending two distinct occupied
residues to 0 and 1, enumerates all positive three-fibre weights,
canonicalizes each under every affine transformation, and deduplicates.
It solves the convolution by polynomial Euclidean inversion in
\(\mathbb F_{13}[X]/(X^{11}-1)\), or \(\mathbb F_{17}\) at a=13.
Every inverse is directly multiplied and cyclically checked to equal
1. All finite candidates for x have invertible polynomials; the script
asserts this rather than assuming it. Both primes are >11, so any valid
y must be their unique modular solution in the allowed interval.
Independently recomputed profile census:

| a | x representatives | excess rotations | exact profiles |
|---:|---:|---:|---:|
|9|44|273|0|
|10|56|8398|0|
|11|70|32066|74|
|12|85|32066|85|
|13|102|8398|0|
|14|115|273|0|

At a=12 the other component has exactly one representative over each
of the 11 projected residues. A support of size three has at most
seven distinct projected differences, so some nonzero projected d
is absent from A-A. The only 11 ordered B-B differences above d
are \(b_{i+d}-b_i\), summing to zero modulo 121. The sum of the 11
different targets \(d+11k\), \(0\le k<11\), is \(11d\not\equiv0
\pmod {121}\). Hence they cannot cover their whole residue class.
This is Hoffman's established transversal obstruction, used in the
relevant nonzero fibre; no classification novelty is claimed.

## Exact lifts at a=11

The a=11 profiles consist of 70 with one doubled y-fibre and every
other fibre singleton, plus four exceptions with two doubles, eight
singletons and one empty fibre. A translation of B puts a unique
double at residue 0 whenever there is only one. This operation
does not change x.

Write a lift of residue i as i+11h, with height h in \(\mathbb F_{11}\).
For a mixed residue j and index i from A's support, put
\(k=(j-i)\bmod11\), \(c=\lfloor(i+k)/11\rfloor\); its contributions
to heights are \(A_i+B_k+c\). Call j ordinary if all three
involved B-fibres are singletons. Since the A sizes sum to 11, full
coverage at an ordinary residue entails that the three translated
height sets form a partition of \(\mathbb F_{11}\).
Every verified profile has an ordinary anchor j0.

Two of the anchor's singleton B-fibre heights can be set to 0 using
the common shear unit \(1+11s\) and an independent B translation by
\(11t\). The shear changes a height in residue k by sk, and the
translation adds t; the two selected residues are distinct, so these
two linear equations are invertible. The remaining anchor height
is enumerated over all 11 possibilities. Separate A translation
by a multiple of 11 rotates the three anchor blocks together,
allowing the first nonempty proper block to be chosen up to cyclic
translation. Thus no admissible basis is lost.

In the principal CSP, for each anchor partition, the relative-shift
constraints compare each ordinary residue j against the anchor.
If the anchor block shifts were \(t_i+c_i^0\), the new shifts
are \(b_{j-i}+c_i\); subtraction and then subtracting the first
block's offset gives exactly the formula in the code. The allowed
relative shifts are precisely the shifts whose three block masks
cover all 11 heights; since their sizes sum to 11, this is a
partition. The search tries every consistent assignment of singleton
heights and restores assignments upon return. The verified ordinary
indices collectively involve every singleton, so no unconstrained
height is skipped. Remaining projected mixed sums are treated by
their fixed singleton contributions and one/two unknown double
contributions. Every distinct unordered pair of heights is considered
for each double; the single-double clauses filter only impossible pairs.
Every full mixed cover is then checked by literal cyclic addition and
same-type rotation differences, so no feasible lift is discarded
without checking the necessary rotation condition.

The independent lift verifier bypasses that relative-shift CSP by
solving linear equations *before* enumerating anchor partitions.
Let \(P_i\) denote the translated blocks of an anchor partition,
and \(s_i=|P_i|\). For any ordinary residue j, put
\(d_i(j)=b_{j-i}+c_i(j)-t_i-c_i^0\).
Since a partition of \(\mathbb F_{11}\) has sum zero modulo 11,
\(\sum_i s_i d_i(j)=0\) is necessary. Independently obtain every
solution for singleton B heights by exact modular RREF and enumerate
all free variables, for every choice of the third anchor height.
For each solution enumerate all anchor partitions, choosing a first
block representative by minimum sorted tuple, not the original
minimum binary mask. Direct checks enforce all ordinary partition
unions and the remaining mixed sums and rotation conditions.

The independent outputs match the principal solver exactly:

| profile group | feasible ordinary assignments | full mixed covers |
|---|---:|---:|
|70 near-transversal cases|8939|2373|
|exception x weights (1,5,5)|252|1|
|(2,5,4)|630|6|
|(3,4,4)|1050|1|
|(3,5,3)|840|10|
|4 exceptions total|2772|18|

Every complete mixed cover fails to cover the rotation residues. This
second proof uses a differently organized exact lift search, without
importing the principal solver. It establishes the exactly-three
support obstruction independently of that program.

## Prior and precise claim

Troy Valiyaparampil, *Progression Bounds for Dihedral Difference Bases
and the Case of Order 242*,
[hexagon:2612.04581v1](https://hexagonmath.org/2612.04581v1),
Theorem 1 proves 23≤Δ(D242)≤24 and the minimum 24 when the rotation
component is a full coset of 11Z/121. The paper's explicit 24-element
witness was independently checked here via polygon permutations in
its own convention. If a component occupies only one residue,
mixed coverage forces it to contain all 11 elements of that residue:
otherwise every opposite residue needs at least two elements,
contradicting its total size ≤14. Symmetry therefore lets the cited
coset result exclude support size one on either side.

Troy Valiyaparampil, *Two-Coset and One-Overlap Obstructions for
Dihedral Difference Bases*,
[hexagon:2612.04582v1](https://hexagonmath.org/2612.04582v1),
Theorem 1 explicitly excludes exactly two residue classes modulo p
on **either** side of a size-(2p+1) basis for all primes p≥7.
Its Theorem 3 treats particular one-overlap size splits at other
primes; these do not solve the a=11,b=12 case above.
The earlier [hexagon:2612.04571v1](https://hexagonmath.org/2612.04571v1)
on prime-square rotation order gives the lower bound 2p+1 and
attributes the transversal sum obstruction to Alan J. Hoffman,
*Cyclic affine planes*, Canad. J. Math. 4 (1952), 295–301,
[DOI](https://doi.org/10.4153/CJM-1952-026-8). These prior papers are
primarily AI-generated preprints, not evidence of external peer review;
their precise theorem statements are credited and not represented as
new results of the present work.

The exactly-three support exclusion is a substantive additional
necessary condition for order 242 beyond the cited one-/two-coset
obstructions. Targeted searches did not locate an equivalent
three-coset result; global priority is not established. The corollary
that both components require at least four support residues uses the
cited earlier results. It does not determine which of 23 or 24 is
the unrestricted minimum. The classical general DBNS classification
for cyclic one-overlap factorizations (Sakuma–Shinohara 2014) does not
give these multi-overlap cases: at the admissible splits the mixed
excess is 5, 9 or 11 rather than 1.

## Replay

g++ -O3 -std=c++17 -Wall -Wextra audit_projection.cpp -o audit_projection
./audit_projection  # writes/recreates PROFILES.tsv
python audit_lifts.py
python audit_known_witness.py

All three recorded stdout files are PROJECTION.log, LIFTS.log,
and WITNESS.log. All exact checks passed.
