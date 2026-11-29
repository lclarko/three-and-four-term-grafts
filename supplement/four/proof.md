# A four-product graft at local binary flip distance five

The selected child has presentation identifier
`0e5ceb622f7331491d9871ac0170ae00823e2e369cf05ce4e81b3f8fe61e45c4`.
Its recorded binary class identifier is
`8d92b3a875f39e6cf67bf802b24614441845ee578f2c096db6292a492d45f37a`.
The class already occurs in HKS. The result here concerns the distance between
the specified receiver and child with the receiver's other 19 terms fixed.

## Replay from HKS

From the extracted supplement directory, run

```sh
python3.15 -I -B supplement/four/verify_example.py /path/to/schemes-tab.tgz
```

The checker authenticates the archive described in the [reader guide](../../README.md),
reads the original source files, reconstructs the integer graft, and checks
the concrete realization of the proof below. The optional argument
`--output example-verification.json` writes a receipt to a fresh file.

The two original members are in
`schemes/20x2+49x+4y6+8y4+11y3+z33+2z28/`.

| Role | Original basename | Original file SHA-256 |
| --- | --- | --- |
| Receiver | `i47w247c258h-004.tab` | `98913857845fe571582eb5111f05255a2ef0c4684d4a3c67c72f18fa06ae3fe1` |
| Donor | `i47w261c258h-000.tab` | `96835f5f266a31dbb49afe5a90937dc6bc0f108a28ffe876c00f612cab32e43f` |

Both use original slots **14, 17, 20, 23**, counting from one. The recipe CSV
uses **13, 16, 19, 22**. Transpose the HKS third factor from trace coordinates
to output coordinates, as in the earlier witness replay. Product-preserving
sign changes can be used to normalize integer terms. Reduce coefficients
modulo two only after checking the signed endpoint identities and the child's
presentation identifier.

The proof uses masks of the three nine-entry factors in input-A, input-B,
output order. Bit zero is entry (1,1), with the remaining entries in row-major
order. In these coordinates

$$
(u,v)=(128,256),\quad(e,f,g)=(128,304,256),
\quad(x,y,z,w)=(32,479,219,24).
$$

The first and third factor masks define the labels below. They determine the
middle-factor assignment in the order $B,E,F,G$, independently of how the
four terms are sorted in the CSV checker.

| Original slot, one-based | Receiver label and middle mask | Child label and middle mask |
| ---: | --- | --- |
| 14 | $G,\ w=24$ | $G,\ x+w=56$ |
| 17 | $B,\ x=32$ | $C,\ x=32$ |
| 20 | $F,\ z=219$ | $F,\ x+z=251$ |
| 23 | $E,\ y=479$ | $E,\ x+y=511$ |

## The paired matrix space

Work over $\mathbb F_2$. Choose independent vectors $u,v$ and independent
vectors $e,f,g$. Pair the first and third tensor positions and write their
outer products as matrices in

$$
S=u\otimes\langle e,f\rangle\ \oplus\ v\otimes\langle e,g\rangle.
$$

Relative to these bases, the elements of $S$ are $2\times3$ matrices.
They are outer products of coefficient vectors from the first and third
positions. The seven nonzero rank-one matrices in $S$ are

| Label | Matrix |
| --- | --- |
| $A$ | $u\otimes e$ |
| $B$ | $u\otimes f$ |
| $C$ | $u\otimes(e+f)$ |
| $D$ | $v\otimes e$ |
| $E$ | $v\otimes g$ |
| $F$ | $v\otimes(e+g)$ |
| $G$ | $(u+v)\otimes e$ |

For first factor $u$, the second factor lies in $\langle e,f\rangle$,
giving $A,B,C$. For first factor $v$, it lies in $\langle e,g\rangle$,
giving $D,E,F$. For first factor $u+v$, it must lie in the intersection
of those spaces, namely $\langle e\rangle$, giving $G$. Every nonzero
rank-one element is therefore listed. Their additive triples are exactly

$$
A+B=C,\qquad D+E=F,\qquad A+D=G.
$$

## Why the basis graph covers every local path

Place the middle factor first in the notation and let

$$
T=x\otimes B+y\otimes E+z\otimes F+w\otimes G.
$$

The middle vectors $x,y,z,w$ are independent. The paired matrices
$B,E,F,G$ are a basis of $S$: $D=E+F$, $A=D+G$, and $B$
provides the remaining direction. Thus the flattening separating the middle
position from the two paired positions has rank four.

Any decomposition of $T$ into four rank-one terms consequently has four
independent middle coefficients and four independent paired matrices spanning
$S$. Conversely, expansion in a rank-one basis of $S$ uniquely determines
the middle coefficients. Over $\mathbb F_2$, a nonzero rank-one matrix has
a unique factorization. This gives a bijection between four-term
decompositions and unordered rank-one bases of $S$.

For basis matrices $M,N$ and middle coefficients $h,j$,

$$
h\otimes M+j\otimes N
=h\otimes(M+N)+(j+h)\otimes N.
$$

When $M+N$ has rank one, $M,N$ share a first or third factor, so this
basis addition is an ordinary flip. Independence of the middle coefficients
excludes flips sharing the middle factor. The three listed additive triples
therefore describe every possible ordinary flip in the local graph.

In the original HKS realization, each of the other 19 products has at least
one factor outside its corresponding movable span. Every term in any
four-term decomposition lies in those spans, so it cannot coincide with a
background term. The checker verifies this fact directly from the source
formulas. All the local states therefore give 23 distinct nonzero terms.

## The path and its lower bound

The receiver basis is $BEFG$ and the child basis is $CEFG$. Their
coefficient identity is

$$
xB+yE+zF+wG=xC+(x+y)E+(x+z)F+(x+w)G.
$$

Here a middle coefficient next to a matrix label denotes their tensor product.
The five-flip path is

$$
BEFG\longrightarrow BDEG\longrightarrow ABDE
\longrightarrow ACDE\longrightarrow CDEG\longrightarrow CEFG.
$$

| Step | Basis | Expansion of $T$ |
| ---: | --- | --- |
| 0 | $BEFG$ | $xB+yE+zF+wG$ |
| 1 | $BDEG$ | $xB+zD+(y+z)E+wG$ |
| 2 | $ABDE$ | $wA+xB+(z+w)D+(y+z)E$ |
| 3 | $ACDE$ | $(x+w)A+xC+(z+w)D+(y+z)E$ |
| 4 | $CDEG$ | $xC+(x+z)D+(y+z)E+(x+w)G$ |
| 5 | $CEFG$ | $xC+(x+y)E+(x+z)F+(x+w)G$ |

The successive replacements are $F\mapsto F+E=D$,
$G\mapsto G+D=A$, $B\mapsto B+A=C$,
$A\mapsto A+D=G$, and $D\mapsto D+E=F$.

At $BEFG$, the only additive triple with two members present is
$D+E=F$. The first move must introduce $D$, replacing either $E$
or $F$. Afterward $B$ remains present and $A,C$ remain absent.
A move removing $B$ or introducing $C$ requires two members of
$A,B,C$, so the second move cannot do either. Every state within two
steps of the receiver contains $B$ and excludes $C$.

Interchanging $B,C$ gives the reverse statement at the child. Its radius-two
ball contains only states with $C$ present and $B$ absent. The two
balls are disjoint. A path of length at most four would have a vertex within
two steps of both endpoints. Together with the displayed path this proves

$$
d_{\mathrm{local}}(BEFG,CEFG)=5.
$$

The proof covers the binary presentations with 19 fixed products. The path
also gives an upper bound of five in the full rank-23 binary flip graph.
Integer endpoint validity comes from the original graft. The intermediate
binary states have not been assigned integer lifts here.

## An additional enumeration check

The seven matrices have 21 independent four-element subsets. Of the
$\binom74=35$ subsets, twelve contain one of the three dependent triples.
The other dependent subsets are $BCDG$ and $AEFG$, whose sums vanish.
The relation space is generated by the three displayed triple relations,
which exhaust the remaining possible four-element dependencies. Thus there
are $35-12-2=21$ bases.

The checker reconstructs every basis's middle coefficients and checks its
binary tensor. It independently derives all literal flip neighbors and
compares them with basis additions. The graph has 21 vertices and 42
distinct undirected edges. Its source layers are $1,2,4,9,4,1$; the child
is the unique state at distance five. This enumeration supplies an extra
check on the proof.

The other four distance-five cases in the selected audit have local
components of 81 states, from rank-one bases of the full $2\times2$
matrix space over $\mathbb F_2$. The complete audit in [paths.csv](paths.csv)
and [verify_paths.py](verify_paths.py) checks their distances along with the
other 945 recipes.
