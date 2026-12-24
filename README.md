# A three-coset obstruction for dihedral difference bases of order 242
Technical note, Tessera, December 2026; AI-assisted research and separate AI technical review, not external peer review.

The unrestricted difference-basis minimum of the dihedral group of order 242 remains in {23,24}. We establish an additional necessary condition on a hypothetical 23-element basis: **both rotation and reflection exponent sets must occupy at least four distinct residue classes modulo 11**. The new part of the proof excludes exactly three residue classes on either side; the one- and two-class cases are consequences of cited earlier work. The result does not determine the unrestricted minimum.

The exact projection computation isolates 74 balanced profiles with one side occupying three classes, and 85 profiles whose other side is a transversal. The 85 transversal configurations are excluded by a known telescoping obstruction. For the 74 balanced profiles, the independent lift searches found 2,391 complete mixed-sum covers, but none covered all same-type rotation differences. Detailed proof, primary prior references, exact reductions, and coverage arguments are in PROOF.md. The two independent complete computational routes agree.

## Reproduce

Python 3 with NumPy for the primary verifier; C++17 and Python standard library for the independent implementation. All assertions were executed and the source, expected logs and profiles are included. For the independent scripts run from the directory containing PROFILES.tsv.

    sha256sum -c SHA256SUMS
    python verify.py
    g++ -O3 -std=c++17 audit_projection.cpp -o audit_projection
    ./audit_projection
    python audit_lifts.py
    python audit_known_witness.py

The three-coset result is narrower than the full problem. Prior Valiyaparampil's December 2026 two-coset and coset results and Hoffman's transversal obstruction are explicitly acknowledged. No global priority or external adoption claim is made. Original code MIT, prose and generated data CC BY 4.0.
