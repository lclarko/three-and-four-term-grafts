"""Verify the selected four-product population and five quotient-distance cases.

From an extracted reader root: python3.15 -I -B
supplement/four/verify_quotient.py ORIGINAL_HKS_ARCHIVE [--output FRESH.json]
Only public reader files and the original authenticated HKS archive are used.
Class assignments are bound to the recorded census, not freshly classified.
"""

import argparse
from collections import Counter, deque
from contextlib import redirect_stdout
from hashlib import sha256
import importlib.util
from itertools import combinations, permutations
import json
from pathlib import Path
import platform
import sys
import time


HERE = Path(__file__).resolve().parent
EXAMPLE = "54a0aa936eab108d912066a106f6a040590fd45ea078035046f86ad012b5017e"
PINS = {
    "replay_example.py": "4102baae7f7551e424707c84131b19a177ac7243f6bbd40fcadc10d79a96fdb4",
    "replay_witnesses.py": "fd72037baf2af7bf435d4c2c879587cdf226b9546ddc7facb5607a10ad3de8cf",
    "supplement/four/verify_paths.py": "83ccfd1775680425dd9924ac551fe8c1a723caff7b7d27d309ca86526f91b065",
    "supplement/four/recount.py": "6ad0cb1fff7aa3f5aea6b51362956950c8f15251a5df01c47aaa6dcdffc0b5a0",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=True, separators=(",", ":")).encode("ascii")


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "Duplicate certificate key")
        result[key] = value
    return result


def reject_nonfinite(value):
    raise ValueError(f"Nonfinite certificate value: {value}")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def state(value):
    result = tuple(tuple(term) for term in value)
    require(result == tuple(sorted(result)), "State is not sorted")
    return result


def check_state(value, paths):
    require(len(value) == len(set(value)) == 23, "State must have 23 distinct terms")
    require(all(len(t) == 3 and all(type(v) is int and 0 < v < 512 for v in t) for t in value),
            "Invalid or zero binary factor")
    require(paths.partial(value) == paths.MULTIPLICATION, "Binary coefficient identity failed")


def neighbors(value):
    """All pairs, all three shared roles, both orientations; all 23 terms free."""
    result = set()
    for i, j in combinations(range(23), 2):
        a, b = value[i], value[j]
        rest = value[:i] + value[i + 1:j] + value[j + 1:]
        for common in range(3):
            if a[common] != b[common]:
                continue
            other = [k for k in range(3) if k != common]
            for left, right in (other, other[::-1]):
                p, q = list(a), list(b)
                p[left] ^= b[left]
                q[right] ^= a[right]
                candidate = tuple(sorted((*rest, tuple(p), tuple(q))))
                if all(all(t) for t in candidate) and len(set(candidate)) == 23:
                    result.add(candidate)
    result.discard(value)
    return result


def ball(root, paths):
    depths = {root: 0}
    pending = deque([root])
    while pending:
        current = pending.popleft()
        check_state(current, paths)
        if depths[current] < 2:
            for candidate in sorted(neighbors(current)):
                if candidate not in depths:
                    depths[candidate] = depths[current] + 1
                    pending.append(candidate)
    return depths


def verify_complete_ball(root, depths, paths):
    """Also callable by the retained semantic omitted-neighbor control."""
    require(depths.get(root) == 0, "Ball has wrong root")
    for current, depth in depths.items():
        require(type(depth) is int and 0 <= depth <= 2, "Invalid radius-two depth")
        check_state(current, paths)
        if depth < 2:
            for candidate in neighbors(current):
                require(candidate in depths and depths[candidate] <= depth + 1,
                        "Ball omits a legal neighbor")
    require(depths == ball(root, paths), "Unreachable state or wrong shortest depth")


def ball_info(depths):
    return {"size": len(depths),
            "layer_counts": dict(sorted(Counter(map(str, depths.values())).items())),
            "sha256": sha256(canonical([[s, depths[s]] for s in sorted(depths)])).hexdigest()}


def signature(value, ranks):
    singles = [tuple(ranks[m] for m in t) for t in value]
    pairs = [tuple(ranks[a[k] ^ b[k]] for k in range(3)) for a, b in combinations(value, 2)]
    return min((tuple(sorted(tuple(t[k] for k in order) for t in singles)),
                tuple(sorted(tuple(t[k] for k in order) for t in pairs)))
               for order in permutations(range(3)))


def totals(value, ranks):
    ranks_of_pairs = [tuple(ranks[a[k] ^ b[k]] for k in range(3))
                      for a, b in combinations(value, 2)]
    return (sum(a + b + c for a, b, c in ranks_of_pairs),
            sum(a * b * c for a, b, c in ranks_of_pairs))


def transpose(matrix):
    return tuple(matrix[3 * c + r] for r in range(3) for c in range(3))


def multiply(a, b):
    return tuple(sum(a[3 * r + k] * b[3 * k + c] for k in range(3)) & 1
                 for r in range(3) for c in range(3))


def determinant(a):
    return (a[0] * (a[4] * a[8] ^ a[5] * a[7])
            ^ a[1] * (a[3] * a[8] ^ a[5] * a[6])
            ^ a[2] * (a[3] * a[7] ^ a[4] * a[6])) & 1


def trace_terms(value):
    # Stored output coefficients W become W^T in trilinear trace coordinates.
    return tuple((tuple(a >> i & 1 for i in range(9)),
                  tuple(b >> i & 1 for i in range(9)),
                  transpose(tuple(c >> i & 1 for i in range(9)))) for a, b, c in value)


def verify_witness(source, target, proof):
    order = proof["factor_order"]
    require(sorted(order) == [0, 1, 2] and all(type(v) is int for v in order), "Invalid role permutation")
    matrices = tuple(tuple(v for row in m for v in row) for m in proof["witness_matrices_U_V_W"])
    require(len(matrices) == 3 and all(len(m) == 9 for m in matrices), "Invalid witness matrix shape")
    require(all(type(v) is int and v in (0, 1) for m in matrices for v in m), "Invalid matrix entry")
    require(all(determinant(m) == 1 for m in matrices), "Singular symmetry matrix")
    bits = sum(v << (9 * k + i) for k, m in enumerate(matrices) for i, v in enumerate(m))
    require(f"{bits:07x}" == proof["witness_bits_hex"], "Witness matrix encoding differs")
    source_order, target_order = proof["source_search_order"], proof["term_mapping_in_search_order"]
    require(all(type(v) is int for v in source_order + target_order)
            and sorted(source_order) == sorted(target_order) == list(range(23)), "Invalid term bijection")
    a, b = trace_terms(source), trace_terms(target)
    odd = sum(order[i] > order[j] for i, j in combinations(range(3), 2)) & 1
    transformed = [tuple(transpose(t[k]) if odd else t[k] for k in order) for t in a]
    checked = 0
    for i, j in zip(source_order, target_order, strict=True):
        for k in range(3):
            left = multiply(matrices[k], transformed[i][k])
            right = multiply(b[j][k], matrices[(k + 1) % 3])
            for x, y in zip(left, right, strict=True):
                require(x == y, "Symmetry witness coefficient relation failed")
                checked += 1
    return {"scalar_equations_checked": checked, "term_bijection_count": 23}


def check_path(encoded, root, paths):
    values = [state(s) for s in encoded]
    require(values and values[0] == root, "Shortcut starts at wrong endpoint")
    for value in values:
        check_state(value, paths)
    for a, b in zip(values, values[1:]):
        require(b in neighbors(a), "Shortcut contains a non-flip edge")
    return values


def verify_factor_map(basis_images, source_span, target_span, paths):
    """Expand a map from basis images and check an isomorphism of factor spans."""
    require(isinstance(basis_images, list) and all(
        isinstance(pair, list) and len(pair) == 2
        and all(type(v) is int and 0 < v < 512 for v in pair)
        for pair in basis_images), "Invalid block factor basis images")
    domain = [pair[0] for pair in basis_images]
    image = [pair[1] for pair in basis_images]
    require(len(paths.span(domain)) == 2 ** len(domain)
            and paths.span(domain) == source_span, "Block map domain is not a source basis")
    require(len(paths.span(image)) == 2 ** len(image)
            and paths.span(image) == target_span, "Block map images are not a target basis")
    mapping = {0: 0}
    for a, b in basis_images:
        mapping.update({x ^ a: y ^ b for x, y in list(mapping.items())})
    require(set(mapping) == source_span and set(mapping.values()) == target_span,
            "Block factor map is not invertible on the whole span")
    return mapping


def verify_block_identities(blocks, proof, paths):
    """Classify the four selected unordered binary block pairs by positive maps and separation."""
    require(proof["format"] == "clark-four-block-identities-v1", "Unknown block identity proof format")
    groups = proof["groups"]
    require(isinstance(groups, list) and len(groups) == 2
            and all(isinstance(group, list) and len(group) == 2 for group in groups),
            "Block identity groups must contain two pairs")
    identities = [key for group in groups for key in group]
    require(all(isinstance(key, str) for key in identities)
            and len(set(identities)) == 4 and set(identities) == set(blocks),
            "Block groups differ from the four selected quotient-distance-five exchanges")
    details = {}
    for key in identities:
        source, target = blocks[key]
        source_spans, target_spans = paths.spans(source), paths.spans(target)
        require(source_spans == target_spans, "Exchanged blocks have different factor spans")
        dimensions = [len(span).bit_length() - 1 for span in source_spans]
        require(sorted(dimensions) == [2, 2, 4], "Block does not have the claimed factor dimensions")
        role = dimensions.index(4)
        overlap = len({t[role] for t in source} & {t[role] for t in target})
        details[key] = {"factor_span_dimensions": dimensions,
                        "four_dimensional_factor": role,
                        "shared_factor_vectors": overlap}
    first_source, first_target = blocks[groups[0][0]]
    second_source, second_target = blocks[groups[0][1]]
    require(proof["first_pair_reversed"] is True
            and first_source == second_target and first_target == second_source,
            "First identity pair is not a literal reversal")
    positive = proof["second_pair_map"]
    require([positive["source"], positive["target"]] == groups[1],
            "Positive block map does not bind the second identity pair")
    source, target = blocks[positive["source"]], blocks[positive["target"]]
    order = positive["target_factor_order"]
    require(isinstance(order, list) and len(order) == 3
            and all(type(v) is int for v in order) and sorted(order) == [0, 1, 2],
            "Invalid block role permutation")
    bases = positive["source_factor_basis_images"]
    require(isinstance(bases, list) and len(bases) == 3, "Expected three block factor maps")
    source_spans, target_spans = paths.spans(source[0]), paths.spans(target[0])
    maps = [verify_factor_map(bases[role], source_spans[role], target_spans[order.index(role)], paths)
            for role in range(3)]
    for left, right in zip(source, target, strict=True):
        mapped = tuple(sorted(tuple(maps[role][term[role]] for role in order) for term in left))
        require(mapped == right, "Positive block map fails on an exchanged side")
    shared_counts = [[details[key]["shared_factor_vectors"] for key in group] for group in groups]
    require(shared_counts == [[1, 1], [0, 0]], "Shared-vector separation differs")
    # A simultaneous invertible map preserves the intersection cardinality of the
    # two factor sets. The unique dimension-four position survives role changes.
    return {"selected_exchanges": 4, "identity_types": 2,
            "equivalence": "Unordered pairs of four-term binary blocks, with factor-position permutations and invertible linear factor-span maps acting simultaneously on both sides.",
            "groups": groups, "blocks": details,
            "first_pair_literal_reversal": True, "second_pair_map": positive,
            "mapped_terms_checked": 8, "shared_vector_counts": shared_counts}


def run(hks, root):
    started = time.monotonic()
    input_names = (*PINS, "supplement/four/manifest.json", "supplement/four/classes.csv.gz",
                   "supplement/four/presentations.csv.gz", "supplement/four/per-arity.csv",
                   "supplement/four/paths.csv", "supplement/four/quotient-certificate.json")
    inputs = {relative: digest(root / relative) for relative in input_names}
    for relative, expected in PINS.items():
        require(digest(root / relative) == expected, f"Public input changed: {relative}")
    paths = load("quotient_public_paths", root / "supplement/four/verify_paths.py")
    recount = load("quotient_public_recount", root / "supplement/four/recount.py")
    _, classes, terms, arities = recount.load_tables()
    classes, terms, populations, increment = recount.recorded_sets(classes, terms, arities)
    rows = paths.read_paths()
    require({r["class_id"] for r in rows} == increment, "Recipes differ from recorded incremental population")
    require(all(terms.get(r["child_TERM"]) == r["class_id"] for r in rows), "Recorded child class binding differs")
    certificate_path = root / "supplement/four/quotient-certificate.json"
    certificate = json.loads(certificate_path.read_text("ascii"), object_pairs_hook=unique_object,
                             parse_constant=reject_nonfinite)
    require(certificate["format"] == "clark-four-quotient-v1", "Unknown quotient certificate format")
    claimed = {r["child"]: r for r in certificate["records"]}
    five = {r["class_id"] + ":" + r["child_TERM"] for r in rows if len(r["moves"]) == 5}
    require(len(claimed) == len(certificate["records"]) == 5 and set(claimed) == five, "Wrong five exceptional pairs")
    with redirect_stdout(sys.stderr):
        endpoints, sources = paths.load_endpoints(hks, rows)
    require({paths.reader.identity("term", sorted(map(paths.reader.gauge_bytes, s))) for s in sources.values()}
            <= populations["P"], "Selected parent outside recorded panel")
    distances = Counter()
    steps = 0
    records = []
    comparisons = collisions = 0
    example = None
    block_pairs = {}
    for row, source, target, background in endpoints:
        # Replay saved paths as upper bounds; no unrestricted shortest claim for the other 945.
        tensor = paths.partial(source)
        current = source
        paths.check_state(current, background, tensor)
        for move in row["moves"]:
            following = paths.apply_move(current, move)
            require(following != current and following in paths.neighbors(current, background), "Invalid saved flip")
            paths.check_state(following, background, tensor)
            current = following
            steps += 1
        require(current == target, "Saved path reaches wrong child")
        distances[str(len(row["moves"]))] += 1
        if len(row["moves"]) < 5:
            continue
        key = row["class_id"] + ":" + row["child_TERM"]
        claim = claimed[key]
        roots = [tuple(sorted(s + background)) for s in (source, target)]
        balls = [ball(s, paths) for s in roots]
        require(claim["source_ball"] == ball_info(balls[0]) and claim["target_ball"] == ball_info(balls[1]),
                "Radius-two coverage fingerprint differs")
        require(not balls[0].keys() & balls[1].keys(), "Unexpected literal path of length at most four")
        signatures = [{s: signature(s, paths.reader.RANK) for s in side} for side in balls]
        matches = [(a, b) for a in balls[0] for b in balls[1] if signatures[0][a] == signatures[1][b]]
        comparisons += len(balls[0]) * len(balls[1])
        collisions += len(matches)
        result = {"child": key, "source_ball": ball_info(balls[0]), "target_ball": ball_info(balls[1]),
                  "literal_distance": 5, "invariant_collision_pairs": len(matches),
                  "cross_pairs_compared": len(balls[0]) * len(balls[1]), "quotient_distance": 5}
        if matches:
            require(len(matches) == 1, "Unexpected additional invariant collision")
            a, b = matches[0]
            require(balls[0][a] == balls[1][b] == 2, "Collision has wrong depths")
            positive = claim["positive"]
            left, right = [check_path(positive[field], endpoint, paths)
                           for field, endpoint in zip(("source_path", "target_path"), roots, strict=True)]
            require(len(left) == len(right) == 3 and left[-1] == a and right[-1] == b,
                    "Positive witness does not bind the unique depth-two collision")
            result["symmetry_verification"] = verify_witness(a, b, positive["witness"])
            # Slot 15 is the receiver's one-based product 16, outside the graft.
            product16 = paths.binary([sources[row["receiver_sha256"]][15]])[0]
            changed = set(left[0]) - set(left[1])
            require(15 not in row["receiver_slots"] and product16 in changed and len(changed) == 2,
                    "Shortcut fails to use original product 16 outside the graft")
            result["shortcut_uses_original_product_16"] = True
            result["quotient_distance"] = 4
        else:
            require("positive" not in claim, "Unexpected positive witness without invariant collision")
            block_pairs[key] = (source, target)
        if row["class_id"] == EXAMPLE:
            values = [{totals(s, paths.reader.RANK) for s in side} for side in balls]
            require(list(map(len, balls)) == [65, 61] and list(map(len, values)) == [63, 60]
                    and values[0].isdisjoint(values[1]), "Two-total example differs")
            example = {"class_id": EXAMPLE, "ball_sizes": [65, 61], "distinct_total_counts": [63, 60],
                       "receiver_values": sorted(values[0]), "child_values": sorted(values[1]),
                       "disjoint": True, "quotient_distance": 5}
        records.append(result)
    require(distances == {"1": 2, "2": 792, "3": 104, "4": 47, "5": 5}
            and steps == 2111, "Saved path population or step count differs")
    require(comparisons == 29007 and collisions == 1 and example is not None, "Five-pair comparison coverage differs")
    require(Counter(r["quotient_distance"] for r in records) == {4: 1, 5: 4}, "Quotient conclusion differs")
    block_identities = verify_block_identities(block_pairs, certificate["block_identities"], paths)
    require(inputs == {relative: digest(root / relative) for relative in input_names},
            "Public input changed during replay")
    return {"status": "PASS", "records": 950, "recorded_population_bindings": 950,
            "checked_recorded_steps": steps, "recorded_path_lengths": dict(sorted(distances.items())),
            "pairs_with_verified_upper_bound_at_most_four": 945, "exceptional_pairs": records,
            "cross_pairs_compared": comparisons, "invariant_collision_pairs": collisions,
            "two_total_example": example, "source_files": len(sources),
            "block_identities": block_identities,
            "hks_archive_sha256": paths.reader.ARCHIVE_SHA, "inputs_sha256": inputs,
            "verifier_sha256": digest(Path(__file__)), "python_version": sys.version,
            "python_build": platform.python_build(), "elapsed_seconds": time.monotonic() - started,
            "scope": "Selected recorded classes; literal rank-23 binary flip graph and quotient by GL(3,2)^3 with all six trace role symmetries. Class assignments are not reclassified."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hks", type=Path, help="Original authenticated HKS schemes-tab archive")
    parser.add_argument("--output", type=Path, help="Write receipt to a fresh JSON file")
    args = parser.parse_args()
    receipt = run(args.hks, HERE.parents[1])
    if args.output:
        with args.output.open("x", encoding="ascii") as stream:
            stream.write(json.dumps(receipt, sort_keys=True, indent=2, ensure_ascii=True) + "\n")
    print(json.dumps(receipt, sort_keys=True, ensure_ascii=True))


if __name__ == "__main__":
    try:
        main()
    except (OSError, UnicodeError, ValueError, KeyError, TypeError) as error:
        raise SystemExit(str(error)) from None
