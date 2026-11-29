"""Check the source-bound four-product graft of shortest local distance five.

Uses Python 3.15 and the standard library. The original HKS archive supplies
the integer formulas. The seven-matrix proof and its 21-state graph are
checked independently of the path checker's neighbor enumeration.
"""

import argparse
from collections import Counter, deque
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify_paths as paths


CHILD = "0e5ceb622f7331491d9871ac0170ae00823e2e369cf05ce4e81b3f8fe61e45c4"
CLASS = "8d92b3a875f39e6cf67bf802b24614441845ee578f2c096db6292a492d45f37a"
RECEIVER = "98913857845fe571582eb5111f05255a2ef0c4684d4a3c67c72f18fa06ae3fe1"
DONOR = "96835f5f266a31dbb49afe5a90937dc6bc0f108a28ffe876c00f612cab32e43f"
SLOTS = (13, 16, 19, 22)
ROUTE = ("BEFG", "BDEG", "ABDE", "ACDE", "CDEG", "CEFG")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def span(vectors):
    values = {0}
    for vector in vectors:
        values |= {value ^ vector for value in values}
    return values


def outer(first, third):
    return sum(third << (9 * index) for index in range(9) if first >> index & 1)


def tensor(state):
    result = 0
    for first, middle, third in state:
        for a, b in product(range(9), repeat=2):
            if first >> a & 1 and middle >> b & 1:
                result ^= third << (81 * a + 9 * b)
    return result


def ordinary_neighbors(state, background):
    """Directly enumerate the two orientations of each shared-factor flip."""
    result = set()
    for i, j in combinations(range(4), 2):
        first, second = state[i], state[j]
        untouched = tuple(term for index, term in enumerate(state) if index not in (i, j))
        for common in range(3):
            if first[common] != second[common]:
                continue
            left, right = tuple(role for role in range(3) if role != common)
            for orientation in (0, 1):
                a, b = list(first), list(second)
                added, other = (left, right) if orientation == 0 else (right, left)
                a[added] ^= second[added]
                b[other] ^= first[other]
                candidate = tuple(sorted(untouched + (tuple(a), tuple(b))))
                if all(all(term) for term in candidate) and len(set(candidate)) == 4:
                    if not set(candidate) & set(background):
                        result.add(candidate)
    result.discard(state)
    return result


def distances(start, graph):
    result = {start: 0}
    pending = deque([start])
    while pending:
        current = pending.popleft()
        for neighbor in graph[current]:
            if neighbor not in result:
                result[neighbor] = result[current] + 1
                pending.append(neighbor)
    return result


def check_example(source, target, background):
    # These are row-major masks of vectors in the original U and output W
    # coefficient spaces, rather than matrices in their trace convention.
    u, v = 128, 256
    e, f, g = 128, 304, 256
    pairs = {
        "A": (u, e), "B": (u, f), "C": (u, e ^ f),
        "D": (v, e), "E": (v, g), "F": (v, e ^ g),
        "G": (u ^ v, e),
    }
    matrices = {name: outer(*pair) for name, pair in pairs.items()}
    by_matrix = {matrix: name for name, matrix in matrices.items()}
    require(len(span((u, v))) == 4 and len(span((e, f, g))) == 8,
            "Outer-factor vectors are dependent")
    source_names = "".join(sorted(by_matrix[outer(a, c)] for a, _, c in source))
    target_names = "".join(sorted(by_matrix[outer(a, c)] for a, _, c in target))
    require((source_names, target_names) == ("BEFG", "CEFG"), "Source basis labels differ")
    coefficients = {by_matrix[outer(a, c)]: b for a, b, c in source}
    require(coefficients == {"B": 32, "E": 479, "F": 219, "G": 24},
            "Source middle coefficients differ")
    space = span(matrices[name] for name in "ABDE")
    require(len(space) == 16 and len(span(matrices[name] for name in source_names)) == 16,
            "Paired matrices do not form a four-dimensional basis")
    require(len(span(coefficients.values())) == 16, "Flattening lacks four independent coefficients")
    rank_one = {outer(a, c) for a in span((u, v)) - {0}
                for c in span((e, f, g)) - {0} if outer(a, c) in space}
    require(rank_one == set(matrices.values()), "The seven matrices are not exhaustive")
    relations = {"".join(names) for names in combinations(sorted(matrices), 3)
                 if matrices[names[0]] ^ matrices[names[1]] ^ matrices[names[2]] == 0}
    require(relations == {"ABC", "ADG", "DEF"}, "Additive triples differ")
    factor_spans = [span(term[role] for term in source) for role in range(3)]
    require(all(any(term[role] not in factor_spans[role] for role in range(3))
                for term in background), "A background term lies in all movable spans")
    original_tensor = tensor(source)
    states = {}
    for names in combinations(sorted(matrices), 4):
        basis = [matrices[name] for name in names]
        if len(span(basis)) != 16:
            continue
        coordinates = {}
        for mask in range(16):
            matrix = 0
            for index, value in enumerate(basis):
                if mask >> index & 1:
                    matrix ^= value
            coordinates[matrix] = mask
        middle = [0] * 4
        for label, value in coefficients.items():
            mask = coordinates[matrices[label]]
            for index in range(4):
                if mask >> index & 1:
                    middle[index] ^= value
        state = tuple(sorted((pairs[label][0], middle[index], pairs[label][1])
                             for index, label in enumerate(names)))
        require(len(span(middle)) == 16 and all(all(term) for term in state),
                "A reconstructed basis state is degenerate")
        require(tensor(state) == original_tensor, "Basis coefficient expansion changes the tensor")
        require(not set(state) & set(background), "A basis state collides with the background")
        states["".join(names)] = state
    require(len(states) == 21 and len(set(states.values())) == 21, "Basis count differs from 21")
    require(states["BEFG"] == source and states["CEFG"] == target, "Literal endpoints differ")
    graph = {}
    inverse = {state: name for name, state in states.items()}
    for name, state in states.items():
        basis_neighbors = set()
        for removed, added in product(name, matrices):
            if added in name:
                continue
            replacement = "".join(sorted(set(name) - {removed} | {added}))
            if replacement in states and matrices[removed] ^ matrices[added] in {
                    matrices[kept] for kept in name if kept != removed}:
                basis_neighbors.add(replacement)
        literal_neighbors = ordinary_neighbors(state, background)
        require(literal_neighbors <= inverse.keys(), "A literal flip leaves the basis model")
        require({inverse[item] for item in literal_neighbors} == basis_neighbors,
                "Ordinary flips disagree with rank-one basis additions")
        graph[name] = basis_neighbors
    forward, backward = distances("BEFG", graph), distances("CEFG", graph)
    require(len(forward) == len(backward) == 21, "The basis graph is disconnected")
    require(sum(map(len, graph.values())) == 84, "Graph edge count differs")
    layers = dict(sorted(Counter(forward.values()).items()))
    require(layers == {0: 1, 1: 2, 2: 4, 3: 9, 4: 4, 5: 1}, "Distance layers differ")
    require(forward["CEFG"] == backward["BEFG"] == 5, "Endpoint distance differs from five")
    first_ball = {name for name, distance in forward.items() if distance <= 2}
    last_ball = {name for name, distance in backward.items() if distance <= 2}
    require(all("B" in name and "C" not in name for name in first_ball)
            and all("C" in name and "B" not in name for name in last_ball)
            and not first_ball & last_ball, "Disjoint-radius-two proof failed")
    require(all(b in graph[a] for a, b in zip(ROUTE, ROUTE[1:])), "The displayed route has a nonedge")
    return {"component_states": 21, "distinct_undirected_edges": 42,
            "flattening_rank": 4, "local_distance": 5,
            "middle_masks_in_BEFG_order": [coefficients[name] for name in "BEFG"],
            "radius_two_intersection": 0, "source_layer_counts": layers,
            "route": ROUTE}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hks", type=Path, help="Original compressed HKS schemes-tab.tgz")
    parser.add_argument("--output", type=Path, help="Write a receipt to a fresh JSON file")
    args = parser.parse_args()
    started = time.monotonic()
    rows = paths.read_paths()
    selected = [row for row in rows if row["child_TERM"] == CHILD]
    require(len(selected) == 1, "Example recipe is missing or repeated")
    row = selected[0]
    require(row["class_id"] == CLASS and row["receiver_sha256"] == RECEIVER
            and row["donor_sha256"] == DONOR, "Example source or class binding differs")
    require(tuple(row["receiver_slots"]) == tuple(row["donor_slots"]) == SLOTS,
            "Example original source slots differ")
    endpoints, sources = paths.load_endpoints(args.hks, selected)
    _, source, target, background = endpoints[0]
    result = check_example(source, target, background)
    result.update({"child_TERM": CHILD, "class_id": CLASS,
                   "elapsed_seconds": time.monotonic() - started,
                   "hks_archive_sha256": paths.reader.ARCHIVE_SHA,
                   "source_files": len(sources), "status": "PASS"})
    if args.output:
        with args.output.open("x", encoding="ascii") as stream:
            stream.write(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError) as error:
        raise SystemExit(str(error)) from None
