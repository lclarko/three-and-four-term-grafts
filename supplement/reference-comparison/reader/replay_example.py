"""Replay the worked graft directly from the two original HKS tables."""

import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
from itertools import batched, combinations, permutations, product
from pathlib import Path
import tarfile


ARCHIVE_SHA = "6f9d4e1755e84ea788583ebb73b9f15766c558354ce00e4f9951aa24245b1b63"
RECEIVER = "schemes/3x3+18x2+48x+4y6+4y5+4y4+11y3+z32+z31+z30/i110w211c23ci-000.tab"
DONOR = "schemes/x3+18x2+50x+4y6+2y5+4y4+13y3+z31+2z29/i139w181c23ci-000.tab"
SLOTS = (4, 5, 20)  # In both original HKS files, counting from zero.
CHILD_TERM = "ae132e97ebed170ab51710b24b52e2931714bc41cf6f484803f0f9c787b5b431"
CHILD_RAW = "622ece4e7daf69c2c26005b6df181566e04b0ed30a8fd5dcd3e7711c10158000"
INTERMEDIATE_TERM = "adc8bcca0cd09e673bfe45edc4e429c6ccf4d2e4b25ebda2a2a60966bff10653"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_scheme(archive, member):
    with archive.extractfile(member) as stream:
        lines = stream.read().decode("ascii").splitlines()
    require(len(lines) == 92, f"Expected 23 four-line blocks in {member}")
    terms = []
    for *rows, rule in batched(lines, 4, strict=True):
        require(rule.strip() == "---------+---------+----------", "Bad block divider")
        sides = zip(*(line.split("|") for line in rows), strict=True)
        left, right, trace = (
            tuple(tuple(map(int, row.split())) for row in side) for side in sides
        )
        # HKS prints its third matrix in trace coordinates.
        factors = (left, right, zip(*trace, strict=True))
        term = tuple(tuple(x for row in side for x in row) for side in factors)
        for vector in term:
            require(len(vector) == 9 and any(vector), "Zero or misshapen factor")
            require(set(vector) <= {-1, 0, 1}, "Non-ternary factor")
        terms.append(term)
    return terms


def gauge_bytes(term):
    """Least encoding under the four sign choices that preserve the tensor."""
    return min(
        bytes(1 + sign * x for sign, side in zip((a, b, a*b), term) for x in side)
        for a, b in product((-1, 1), repeat=2)
    )


def identity(kind, blocks):
    prefix = b"\0".join((b"atoe.scheme-identity.v1", kind.encode("ascii"), b"3,3,3,23,Z,row-major", b""))
    return sha256(prefix + b"".join(blocks)).hexdigest()


def coefficients(terms):
    return tuple(
        sum(u[i] * v[j] * w[k] for u, v, w in terms)
        for i, j, k in product(range(9), repeat=3)
    )


def binary_rank(vector):
    rows = [sum((value & 1) << column for column, value in enumerate(row))
            for row in batched(vector, 3, strict=True)]
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def binary_rank_signature(terms):
    """Complete single/pair rank lists, canonical under the six role orders."""
    singles = [tuple(binary_rank(side) for side in term) for term in terms]
    pairs = [tuple(binary_rank(tuple(a ^ b for a, b in zip(left, right, strict=True)))
                   for left, right in zip(first, second, strict=True))
             for first, second in combinations(terms, 2)]
    return min((tuple(sorted(tuple(row[i] for i in order) for row in singles)),
                tuple(sorted(tuple(row[i] for i in order) for row in pairs)))
               for order in permutations(range(3)))


def verify_scheme(terms, name, target):
    require(len(terms) == 23, f"{name} has the wrong number of terms")
    require(all(len(term) == 3 and all(len(side) == 9 and any(side) for side in term)
                for term in terms), f"{name} has a zero or misshapen factor")
    require(len(set(map(gauge_bytes, terms))) == 23, f"{name} repeats an integer term")
    binary = [tuple(tuple(value & 1 for value in side) for side in term) for term in terms]
    require(all(all(any(side) for side in term) for term in binary)
            and len(set(binary)) == 23, f"{name} loses or repeats a binary term")
    require(coefficients(terms) == target, f"{name} fails the integer tensor check")


def verify_pair_path(receiver, child, before, after, receiver_rest, target):
    # The first move transfers xpF between the two terms sharing p.  Obtain E
    # directly from the last receiver term, whose output factor already is E.
    x, p, _ = before[0]
    _, _, e = before[2]
    y, _, f = after[1]
    middle = [(x, p, e), (y, p, f), before[2]]
    require(before[0][1] == before[1][1] == p, "First pair does not share p")
    require(coefficients(before[:2]) == coefficients(middle[:2]), "First pair move differs")
    require(middle[0][2] == middle[2][2] == after[0][2] == after[2][2],
            "Second pair does not share E")
    require(coefficients((middle[0], middle[2])) == coefficients((after[0], after[2])),
            "Second pair move differs")
    intermediate = receiver_rest + middle
    verify_scheme(intermediate, "intermediate", target)
    require(identity("term", sorted(map(gauge_bytes, intermediate))) == INTERMEDIATE_TERM,
            "Intermediate TERM differs")
    for binary in (False, True):
        encode = (lambda term: tuple(tuple(value & 1 for value in side) for side in term)) if binary else gauge_bytes
        sets = [set(map(encode, scheme)) for scheme in (receiver, intermediate, child)]
        require((len(sets[0] & sets[1]), len(sets[1] & sets[2]), len(sets[0] & sets[2]))
                == (21, 21, 20), "Pair-path common-term counts differ")
    require(len({binary_rank_signature(scheme)
                 for scheme in (receiver, intermediate, child)}) == 3,
            "Rank signatures do not separate the three path vertices")


def replay(path):
    packed = path.read_bytes()
    require(sha256(packed).hexdigest() == ARCHIVE_SHA, "HKS archive SHA-256 mismatch")
    with tarfile.open(fileobj=BytesIO(packed), mode="r:gz") as archive:
        receiver, donor = (read_scheme(archive, member) for member in (RECEIVER, DONOR))
    before, after = ([source[i] for i in SLOTS] for source in (receiver, donor))
    partial = coefficients(before)
    require(any(partial) and partial == coefficients(after), "Partial tensors differ or vanish")
    receiver_rest = [term for i, term in enumerate(receiver) if i not in SLOTS]
    child = receiver_rest + after
    parent_ids = Counter(map(gauge_bytes, receiver))
    child_ids = list(map(gauge_bytes, child))
    require(len(set(child_ids)) == 23, "Child contains a repeated term")
    require((parent_ids & Counter(child_ids)).total() == 20, "Effective size differs from three")
    require(identity("raw", child_ids) == CHILD_RAW, "Transported child RAW differs")
    require(identity("term", sorted(child_ids)) == CHILD_TERM, "Canonical child TERM differs")
    # Input coordinates are A_ij and B_lm. Their output is E_im if j=l.
    target = tuple(
        int(a % 3 == b // 3 and c == 3*(a // 3) + b % 3)
        for a, b, c in product(range(9), repeat=3)
    )
    for name, scheme in (("receiver", receiver), ("donor", donor), ("child", child)):
        verify_scheme(scheme, name, target)
    verify_pair_path(receiver, child, before, after, receiver_rest, target)
    print("Both parents, the intermediate and the child pass all 729 integer equations apiece.")
    print("Each has 23 active distinct terms over the integers and modulo two.")
    print("Two tensor-preserving pair moves give three signature-distinct binary vertices.")
    print("Successive common-term counts: 21 and 21. Receiver and child share 20 terms.")
    print("Effective size 3. Identical nonzero partial tensors.")
    print("Intermediate TERM:", INTERMEDIATE_TERM)
    print("Canonical child TERM:", CHILD_TERM)
    for (a, b, c), value in zip(product(range(9), repeat=3), partial, strict=True):
        if value:
            print(f"{value:+d} a{a//3+1}{a%3+1} b{b//3+1}{b%3+1} E{c//3+1}{c%3+1}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hks_archive", type=Path)
    replay(parser.parse_args().hks_archive)
