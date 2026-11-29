# Attribution and local provenance

Marijn J. H. Heule, Manuel Kauers and Martina Seidl published the HKS formula collection. It includes schemes from earlier work, which they credit on the collection page. Obtain the original ASCII archive separately from the source linked in the README. This local reader package contains source-file digests, slot recipes and verification code. [HKS collection page](http://www.algebra.uni-linz.ac.at/research/matrix-multiplication/about.html)

Andrew Igorevich Perminov authored the rank-23 dataset at release v1.0, commit `500c2942cf213d8506a9be76118d3c8d06ba5c05`, and the accompanying paper *So Many Ways to Multiply 3 × 3 Matrices: A Large Dataset of Rank-23 Schemes*. Obtain the dataset separately with its original MIT license and citation metadata. [arXiv:2611.31155v1](https://arxiv.org/abs/2611.31155v1)

Lane Clark's SMRT manuscript edition 19 supplies `hks_witnesses.csv`, `paths.csv`, `replay_example.py`, `replay_witnesses.py`, `verify_paths.py` and the independently authored portable symmetry checker copied as `symmetry_check.py`. Their bytes match the sources identified in the reader manifest and the enclosing run. The bundled `RIGHTS.md` gives the draft's reuse terms, including the MIT notice for the verification code and Creative Commons attribution for the data. `CITATION.cff` identifies the edition 25 companion. The encompassing supplement provides its version-specific DOI.

`import_release.py` derives from the importer retained for this investigation. Edition 21 adds pinned Git-blob authentication of the consumed index and formula bytes, and enforces the documented index digest. `smrt/__init__.py` and `smrt/tensor.py` are copied unchanged from SMRT revision `919069980afff0bd48f0a74f7d55a307b2f27a0a`. They satisfy its sole package dependency. `headline_check.py` and the compact certificate capsule were produced for this local investigation. The independent portable checker validates the saved transformations against the freshly reconstructed factors.

The archive is a local reproducibility artifact. Creating it does not publish the manuscript or distribute it externally.

Edition 25 extends `headline_check.py` with an optional comparison against the original HKS and Hell's Bells references and a generated 526-class list. The reference readers, importer, recipes and certificate capsule retain their edition 24 bytes. The predecessor nested archive has SHA-256 `c60a1dd7efac7389275ce0344d896b96b48d322493d405da5448d2dd62885e31`. The manifest retains its source records and binds the changed checker and instructions to this edition.

Hell's Bells was produced by Erik Mårtensson, Paul Stankovski Wagner and Joshua Stapleton. This reader obtains their original formula files separately and authenticates their pinned Git subtree. [Pinned collection](https://github.com/werekorren/fmm_add_reduction/tree/4fb9b38f009f1ee24bab1f40f253902328184517/algorithms/hells_bells/333)
