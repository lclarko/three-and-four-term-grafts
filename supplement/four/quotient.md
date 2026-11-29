# Four-product grafts five ordinary flips apart

**Reader edition 25 · 26 November 2026**

A single four-product integer graft can join binary symmetry classes exactly
five ordinary flips apart at rank 23, with all 23 products free. The leading
recipe is `54a0aa936eab`. The earlier `8d92b3a875f3` recipe illustrates a
necessary distinction: its literal distance is five, but its quotient distance
is four. Both still have local distance five when the other 19 products remain
fixed.

## One command from original HKS

From the repository root, run

```sh
python3.15 -I -B supplement/four/verify_quotient.py /path/to/schemes-tab.tgz
```

The checker uses the Python standard library and the separately obtained
original HKS archive. The [reader guide](../../README.md) gives its acquisition
link and required SHA-256. No Hell's Bells input, SMRT installation, stored
classification database or network access is needed for this distance check.
The included [certificate](quotient-certificate.json) identifies the five
recipes through their full class and child identifiers. The authenticated
[paths.csv](paths.csv) binds the original source-file digests and slots and
supplies the existing five-step upper paths. Slots in the machine files count from zero.

## Graph and exact distances

A literal state is an unordered set of 23 distinct nonzero rank-one binary
summands. An edge is an ordinary flip on an eligible pair of terms. Both flip
orientations and every eligible pair among all 23 terms are included; zero
terms, repeats and changes of rank are excluded. A quotient vertex identifies
term order, three invertible changes of index basis over F₂ and all six role
symmetries. Odd role permutations transpose the factors in trace coordinates.
The graph stays at rank 23 throughout.

| Selected child class prefix | Fixed 19 products | All products free, literal | All products free, modulo symmetry |
| --- | ---: | ---: | ---: |
| `0abadd38cac0` | 5 | 5 | 5 |
| `1d6505f71c8a` | 5 | 5 | 5 |
| `3b95ecc4dd3a` | 5 | 5 | 5 |
| `54a0aa936eab` | 5 | 5 | 5 |
| `8d92b3a875f3` | 5 | 5 | 4 |

The checker reconstructs the integer parents and grafts from HKS and checks
their tensor identities before reduction modulo two. It regenerates both
radius-two literal neighborhoods for each pair, checks the binary tensor
identities and replays all 950 saved upper paths (2,111 edges), including the five
five-step paths. The other 945 paths give upper bounds of at most four; this
checker does not repeat their local shortest-path exclusions. The two neighborhoods have
no identical state in any case, excluding literal paths of length at most four.

For a quotient path of length at most four, split at a midpoint. Symmetries
preserve flips, so each half-path lifts from its respective endpoint to
literal midpoints that are equivalent. Thus disjoint invariant values on the
two radius-two neighborhoods exclude every such quotient path. Conversely,
equivalent midpoints give a quotient path with length at most the sum of their
depths. The full rank signature separates every cross-pair in the first four
rows. In the last row exactly one cross-pair has equal full signatures, at
depths two and two. A signature match alone does not prove equivalence: the
explicit basis and role transformation does.

## The two-integer lower bound for the leading example

Use receiver `i47w257c358i-000.tab` and donor `i32w263c369i-000.tab`.
In both files choose products 14, 17, 20 and 23, counting from one. The
full file digests and zero-based slots are fixed in the certificate and path
table. Replacing the receiver's four products with the donor's preserves
the exact integer partial tensor.

The edition 24 manuscript displays the four removed and four inserted terms in integer output coordinates and their common partial tensor. Its five-flip table uses output-coordinate W. The symmetry action uses the trace-coordinate factor Z = Wᵀ. The source-bound recipe and verification programs retain their original coordinate conventions.

For the selected four source terms the dimensions of the spans of the coefficient vectors in the first, second and third positions over F₂ are 2, 4 and 2. The donor block has the same dimensions. To recover each dimension from the factor masks, begin with the singleton set containing zero. For each of the four masks x, adjoin s XOR x for every s already in the set. The final sets have 4, 16 and 4 elements. A common nonzero factor in a position would give dimension one.

For each unordered pair of terms, let a,b,c be the binary 3 by 3 matrix ranks
of the sums of the first, second and third factors. Over the 253 pairs define

- I1 as the sum of a+b+c;
- I2 as the sum of abc.

Invertible left and right multiplication and transposition preserve matrix
rank. Role permutations permute a,b,c. Consequently (I1,I2) is constant on each
symmetry orbit. The receiver's radius-two neighborhood has 65 states giving
63 distinct pairs; the child's has 61 states giving 60. The two lists are
disjoint. The checker recomputes both lists. In its receipt, each pair in `receiver_values` and `child_values` lists I1 first and I2 second. This proves the lower bound five without a full orbit search. The
existing five flips attain it.

## Why the earlier example saves a flip

For `8d92b3a875f3`, the saved shortcut uses a receiver product outside the
four-product graft. Its first step uses original products 16 and 17, which
share their middle factor. Two flips from each endpoint reach equivalent
states. The certificate supplies the term bijection, invertible index-basis
matrices and role reversal, including the trace-coordinate transpositions.
The checker verifies the transformation on all 23 terms. Neighborhood
comparison excludes shorter quotient paths, so the quotient distance is
exactly four. Every midpoint pair with depths summing to at most three has different signatures.

The [complete 21-state proof](proof.md) and `verify_example.py` remain part
of the supplement. They prove exact distance five in the smaller graph with
19 products fixed; the shortcut does not contradict that proposition.

## Two block-identity types among the four selected distance-five exchanges

An isomorphism of tensor identities applies one invertible linear map to
each factor span, with the same maps on both sides of the identity.
[Jakob Moosbauer, *Search Techniques for Matrix Algorithms* (doctoral thesis, Johannes Kepler University Linz, 2023), Definition 4.15, p. 48](https://epub.jku.at/obvulihs/download/pdf/9217131#page=54)

Here we also allow a common permutation of the three factor positions and
treat the two four-term binary blocks as an unordered pair. The maps act on
factor coefficient vectors and need not extend to a symmetry of the complete scheme.

Under this equivalence the four selected exchanges attaining quotient
distance five give exactly two types.

| Type | Selected child class prefixes | Identification |
| --- | --- | --- |
| A | `0abadd38cac0`, `1d6505f71c8a` | The two binary blocks are literally reversed. |
| B | `3b95ecc4dd3a`, `54a0aa936eab` | The simultaneous maps below carry both blocks of the first exchange to those of the second. |

The source factors for the type B map are denoted by U,V,W. Their dimensions
are 2,2,4, and the target factors have dimensions 2,4,2. Use the target factor
order

$$
(U',V',W')=(L_U(U),L_W(W),L_V(V)).
$$

The following images of basis vectors define the three linear maps.

| Source factor | Source basis masks | Corresponding target masks |
| --- | --- | --- |
| U | 1, 8 | 256, 384 |
| V | 130, 260 | 128, 256 |
| W | 5, 506, 146, 2 | 292, 227, 195, 219 |

A mask encodes a binary coefficient vector in row-major order. Bit i, counted
from zero, is coefficient i of the corresponding input linear form or output
matrix. Thus W uses output coordinates, as in `verify_paths.py`, and addition
of vectors is bitwise XOR. Extend each row of the table linearly over F₂.
The source and image lists have the stated equal dimensions, so each map is
invertible between its spans. Applying these same maps to every receiver
term and every donor term gives the two target blocks as unordered sets.
Together with the literal reversal for type A, this proves that there are
at most two types.

To separate the types, find the unique four-dimensional factor position in
each exchange. Count the vectors shared by the two sets of factors in that
position. The counts for `0abadd38cac0`, `1d6505f71c8a`, `3b95ecc4dd3a` and
`54a0aa936eab` are 1,1,0,0, respectively. A simultaneous invertible map
preserves intersection cardinality, a role permutation carries the unique four-dimensional position to its
counterpart, and reversing the exchange preserves the count. Thus types A
and B are inequivalent, proving exactly two types among these four selected
exchanges.

The same [reader command](verify_quotient.py) reconstructs these four pairs
from the HKS sources and exchanged slots in [paths.csv](paths.csv), verifies
the maps on both blocks, and recomputes the separating counts. The local
identity classification concerns these partial decompositions. The
full-scheme distance-five claims use the complete 23-term neighborhoods
and invariant comparisons above.

## Consequence for the matched experiment and scope

Of the 950 selected receiver–child pairs, 945 already have local paths of
length at most four. Those paths remain valid upper bounds in the quotient
graph with all terms free. The five pairs above therefore prove that the
maximum quotient distance over these 950 selected pairs is five, attained by
exactly four pairs. The statement concerns the selected recipes, rather than
all constructions for the corresponding classes.

The [matched census in the full edition 25 supplement](../../README.md#full-edition-25-supplement) still counts 950 classes added to its
6,699-class baseline, giving 7,649. A separate certificate verifies the complete partition of the retained matched-panel presentations. Table S1 uses recorded historical classifications. The quotient proof does not depend on those
decisions, and it does not rerun the generation or complete classification.
All five child classes are recorded as HKS-present. The four selected quotient-distance-five children are absent from every directly reducible presentation in Perminov v1.0 under the manuscript’s binary action. The [separate comparison reader](../reference-comparison/reader/README.md) verifies those child-class decisions. The three-term census,
mixed panel, reference absences and additive-cost screening retain their
separate meanings. The distances concern binary intermediates, not integer
flip paths, lower ranks, additive circuit costs, rational inequivalence or
priority.
