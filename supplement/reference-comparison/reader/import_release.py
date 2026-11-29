"""One-time, exact JSON importer for the pinned Perminov v1.0 release.

Read source data only. Preserve all 23 terms, including any degenerate terms.
The release's W rows already use cyclic trace coordinates. The independent
SMRT direct-output check below explicitly transposes those spatial coordinates.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from hashlib import sha1, sha256
import json
from math import gcd, lcm
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

from smrt.tensor import verify_brent_equations


PIN = "500c2942cf213d8506a9be76118d3c8d06ba5c05"
INDEX_SHA256 = "aaf4a0ac23aad1575b684d59a497981fa28321d5c11d76763299c36008a70a54"
EXPECTED = {"ZT": 21585, "Z": 22130, "Q": 18314}
RINGS = {"ZT": "ternary", "Z": "integer", "Q": "rational"}
EXPECTED_CYCLIC = tuple(
    int((a % 3 == b // 3) and (b % 3 == c // 3) and (c % 3 == a // 3))
    for a in range(9) for b in range(9) for c in range(9)
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique_pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON key {key}")
        result[key] = value
    return result


def read_json(raw):
    return json.loads(raw, object_pairs_hook=unique_pairs,
                      parse_constant=lambda value: require(False, f"nonfinite {value}"))


def encoded(value):
    return json.dumps(value, ensure_ascii=True, sort_keys=True, separators=(",", ":")) + "\n"


def pretty(path, value):
    path.write_text(json.dumps(value, ensure_ascii=True, sort_keys=True, indent=2) + "\n",
                    encoding="ascii")


def parse_coefficient(value):
    require(type(value) is int or type(value) is str, "coefficient must be integer or rational string")
    result = Fraction(value)
    return result.numerator if result.denominator == 1 else result


def parse_formula(raw, ring):
    data = read_json(raw)
    require(data["dimension"] == [3, 3, 3] and data["rank"] == 23, "dimensions/rank")
    factors = []
    for side in ("u", "v", "w"):
        matrix = data[side]
        require(type(matrix) is list and len(matrix) == 23, f"{side} term count")
        rows = []
        for row in matrix:
            require(type(row) is list and len(row) == 9, f"{side} row width")
            rows.append(tuple(parse_coefficient(value) for value in row))
        factors.append(tuple(rows))
    terms = tuple(tuple(factor[t] for factor in factors) for t in range(23))
    values = [value for term in terms for side in term for value in side]
    require(sum(value != 0 for value in values) == data["nnz"], "nnz mismatch")
    if ring == "ZT":
        require(all(type(value) is int and value in (-1, 0, 1) for value in values), "nonternary ZT")
    if ring == "Z":
        require(all(type(value) is int for value in values), "noninteger Z")
    return terms, data


def integer_scaled_terms(terms):
    scaled = []
    for term in terms:
        factors = []
        denominator = 1
        for side in term:
            scale = lcm(*(value.denominator if isinstance(value, Fraction) else 1 for value in side))
            denominator *= scale
            factors.append(tuple(int(value * scale) for value in side))
        scaled.append((tuple(factors), denominator))
    return scaled


def verify_exact(terms):
    """Clear denominators exactly, then contract all sparse integer factors."""
    scaled = integer_scaled_terms(terms)
    common = lcm(*(denominator for _, denominator in scaled))
    observed = [0] * 729
    for factors, denominator in scaled:
        weight = common // denominator
        left, right, output = [[(i, value) for i, value in enumerate(side) if value]
                               for side in factors]
        for i, a in left:
            for j, b in right:
                product = weight * a * b
                offset = i * 81 + j * 9
                for k, c in output:
                    observed[offset + k] += product * c
    for index, (actual, expected) in enumerate(zip(observed, EXPECTED_CYCLIC, strict=True)):
        require(actual == common * expected, f"original tensor mismatch at cyclic coordinate {index}")
    return 729


def verify_accepted_direct(terms):
    """Exercise SMRT's normal verifier with its direct output W convention."""
    u = [term[0] for term in terms]
    v = [term[1] for term in terms]
    w = [[terms[t][2][3 * (k % 3) + k // 3] for t in range(23)] for k in range(9)]
    return verify_brent_equations(u, v, w, 23)


def reduced_masks(terms):
    return tuple(tuple(sum((value.numerator & 1 if isinstance(value, Fraction) else value & 1) << i
                           for i, value in enumerate(side)) for side in term) for term in terms)


def verify_binary(masks):
    """Contract the untouched 23-term binary presentation as a 729-bit tensor."""
    observed = 0
    for term in masks:
        support = [[i for i in range(9) if side >> i & 1] for side in term]
        for i in support[0]:
            for j in support[1]:
                for k in support[2]:
                    observed ^= 1 << (i * 81 + j * 9 + k)
    expected = sum(bit << i for i, bit in enumerate(EXPECTED_CYCLIC))
    require(observed == expected, "binary tensor mismatch")
    return 729


def original_degeneracies(terms):
    groups = defaultdict(list)
    zeros = []
    for t, (factors, denominator) in enumerate(integer_scaled_terms(terms)):
        if any(not any(side) for side in factors):
            zeros.append(t)
            continue
        primitive = []
        numerator = 1
        for side in factors:
            divisor = reduce(gcd, side)
            if next(value for value in side if value) < 0:
                divisor = -divisor
            numerator *= divisor
            primitive.append(tuple(value // divisor for value in side))
        groups[tuple(primitive)].append((t, Fraction(numerator, denominator)))
    duplicates = []
    for group in groups.values():
        if len(group) > 1:
            weights = [weight for _, weight in group]
            duplicates.append({"term_indices": [t for t, _ in group],
                               "weights": [str(weight) for weight in weights],
                               "sum": str(sum(weights)),
                               "complete_cancellation": sum(weights) == 0,
                               "opposite_weight_pair": any(-weight in weights for weight in weights)})
    return {"zero_terms": zeros, "proportional_term_groups": duplicates}


def binary_degeneracies(masks):
    groups = defaultdict(list)
    zeros = []
    for t, term in enumerate(masks):
        if 0 in term:
            zeros.append(t)
        else:
            groups[term].append(t)
    duplicates = [{"term_indices": indices, "cancelling_pairs": len(indices) // 2,
                   "residual_multiplicity_mod2": len(indices) % 2}
                  for indices in groups.values() if len(indices) > 1]
    return {"zero_terms": zeros, "duplicate_term_groups": duplicates}


def pinned_json_blobs(source):
    """Get immutable JSON blob identities directly from the pinned commit."""
    raw = subprocess.check_output([
        "git", "--no-replace-objects", "-C", str(source), "ls-tree", "-r", "-z",
        "--full-tree", PIN, "--", "dataset.json", "schemes",
    ])
    blobs = {}
    for record in raw.split(b"\0"):
        if not record:
            continue
        metadata, path_raw = record.split(b"\t", 1)
        path = path_raw.decode("utf-8")
        if not path.endswith(".json"):
            continue
        mode, kind, identity = metadata.decode("ascii").split()
        require(mode == "100644" and kind == "blob", "release JSON is not a regular Git blob")
        require(path not in blobs, "duplicate pinned JSON path")
        blobs[path] = identity
    require(len(blobs) == sum(EXPECTED.values()) + 1 and "dataset.json" in blobs,
            "pinned JSON inventory differs")
    return blobs


def read_authenticated(source, identifier, blobs):
    """Authenticate the same bytes that the importer subsequently parses."""
    require(identifier in blobs, "source JSON is absent from the pinned commit")
    raw = (source / identifier).read_bytes()
    header = f"blob {len(raw)}\0".encode("ascii")
    require(sha1(header + raw, usedforsecurity=False).hexdigest() == blobs[identifier],
            f"source bytes differ from pinned release: {identifier}")
    return raw


def inventory_index(source, blobs):
    index_raw = read_authenticated(source, "dataset.json", blobs)
    require(sha256(index_raw).hexdigest() == INDEX_SHA256, "release index digest differs")
    index = read_json(index_raw)
    entries = []
    for pattern, metadata in index.items():
        require(metadata["ring"] in RINGS, "unknown ring")
        path = Path("schemes") / pattern / (metadata["filename"] + ".json")
        require(path.as_posix().startswith("schemes/") and ".." not in path.parts, "source path")
        entries.append((path.as_posix(), metadata["ring"], metadata))
    require(len({item[0] for item in entries}) == len(entries), "duplicate source formula path")
    counts = dict(Counter(ring for _, ring, _ in entries))
    require(counts == EXPECTED, f"release ring counts {counts}")
    require({entry[0] for entry in entries} == set(blobs) - {"dataset.json"},
            "release index differs from pinned JSON inventory")
    actual = {path.relative_to(source).as_posix() for path in (source / "schemes").rglob("*.json")}
    require(actual == {entry[0] for entry in entries}, "physical JSON inventory differs from release index")
    return sorted(entries), {"sha256": sha256(index_raw).hexdigest(), "bytes": len(index_raw), "counts": counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mode", choices=("pilot", "full"), required=True)
    parser.add_argument("--sample-per-ring", type=int, default=32)
    parser.add_argument("--cpu-seconds", type=float, required=True)
    parser.add_argument("--wall-seconds", type=float, required=True)
    args = parser.parse_args()
    cpu_start, wall_start = time.process_time(), time.monotonic()
    require(sys.version_info[:3] == (3, 15, 1), "qualification interpreter must be CPython 3.15.1")
    require(not sysconfig_free_threaded(), "standard build required")
    require(subprocess.check_output(["git", "--no-replace-objects", "-C", str(args.source), "rev-parse", "HEAD"], text=True).strip() == PIN,
            "release pin differs")
    blobs = pinned_json_blobs(args.source)
    entries, index = inventory_index(args.source, blobs)
    if args.mode == "pilot":
        selected = []
        for ring in RINGS:
            group = [entry for entry in entries if entry[1] == ring]
            selected.extend(group[i * (len(group) - 1) // (args.sample_per_ring - 1)]
                            for i in range(args.sample_per_ring))
        entries = sorted(selected)
    args.output.mkdir(parents=True, exist_ok=False)
    pretty(args.output / "command.json", {"argv": sys.argv, "python": sys.executable,
           "version": sys.version, "platform": platform.platform(), "source_commit": PIN,
           "index": index, "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
           "cpu_limit_seconds": args.cpu_seconds, "wall_limit_seconds": args.wall_seconds})
    counts, denominators, denominator_formulas = Counter(), Counter(), Counter()
    issues, failures, timings = Counter(), [], defaultdict(lambda: {"formulas": 0, "cpu_seconds": 0.0, "wall_seconds": 0.0})
    completed = False
    with (args.output / "inventory.jsonl").open("x", encoding="ascii") as inventory, \
         (args.output / "external.jsonl").open("x", encoding="ascii") as external:
        for number, (identifier, ring, metadata) in enumerate(entries):
            if time.process_time() - cpu_start >= args.cpu_seconds or time.monotonic() - wall_start >= args.wall_seconds:
                failures.append({"reason": "resource_limit", "next_id": identifier})
                break
            item_cpu, item_wall = time.process_time(), time.monotonic()
            raw = read_authenticated(args.source, identifier, blobs)
            row = {"id": identifier, "source_sha256": sha256(raw).hexdigest(), "bytes": len(raw),
                   "ring": ring, "eligible": False}
            try:
                terms, data = parse_formula(raw, ring)
                require(data["nnz"] == metadata["nnz"], "index/formula nnz mismatch")
                ds = Counter(str(value.denominator if isinstance(value, Fraction) else 1)
                             for term in terms for side in term for value in side)
                denominators.update(ds)
                denominator_formulas.update(ds.keys())
                row["reduced_denominators"] = dict(sorted(ds.items(), key=lambda item: int(item[0])))
                row["original_tensor_equations"] = verify_exact(terms)
                if args.mode == "pilot":
                    row["accepted_direct_tensor_equations"] = verify_accepted_direct(terms)
                row["original_degeneracies"] = original_degeneracies(terms)
                odd = all(int(value) % 2 for value in ds)
                if odd:
                    cohort = RINGS[ring] if ring != "Q" else "rational_odd"
                    masks = reduced_masks(terms)
                    row["binary_tensor_equations"] = verify_binary(masks)
                    row["binary_degeneracies"] = binary_degeneracies(masks)
                    row["eligible"] = True
                    row["cohort"] = cohort
                    warnings = {key: value for key, value in row.items() if key.endswith("degeneracies")
                                and any(value.values())}
                    external.write(encoded({"id": identifier, "cohort": cohort, "source_sha256": row["source_sha256"],
                                            "terms": masks, "warnings": warnings}))
                else:
                    row["cohort"] = "rational_even"
                    row["exclusion_reason"] = "even_reduced_denominator"
                counts[row["cohort"]] += 1
                for scope in ("original", "binary"):
                    for issue, value in row.get(scope + "_degeneracies", {}).items():
                        if value:
                            issues[f"{row['cohort']}:{scope}:{issue}"] += 1
            except (ValueError, KeyError, TypeError, ZeroDivisionError) as error:
                row["failure"] = str(error)
                counts["failed"] += 1
                failures.append({"id": identifier, "reason": str(error)})
            inventory.write(encoded(row))
            timing = timings[ring]
            timing["formulas"] += 1
            timing["cpu_seconds"] += time.process_time() - item_cpu
            timing["wall_seconds"] += time.monotonic() - item_wall
            if (number + 1) % 1000 == 0:
                print(encoded({"processed": number + 1, "counts": counts,
                               "cpu_seconds": time.process_time() - cpu_start,
                               "wall_seconds": time.monotonic() - wall_start}), end="", flush=True)
        else:
            completed = True
    summary = {"mode": args.mode, "completed": completed, "selected_count": len(entries),
               "source_authentication": {"commit": PIN, "pinned_json_blobs": len(blobs),
                                         "consumed_formula_blobs": number + 1 if completed else sum(counts.values()),
                                         "index_sha256": index["sha256"],
                                         "method": "Git blob identities from the pinned commit, checked on the exact consumed bytes; replacement objects disabled"},
               "counts": counts, "issues_by_formula_count": issues, "failures": failures,
               "coefficient_denominator_counts": dict(sorted(denominators.items(), key=lambda item: int(item[0]))),
               "formula_denominator_counts": dict(sorted(denominator_formulas.items(), key=lambda item: int(item[0]))),
               "timings_by_ring": dict(timings), "cpu_seconds": time.process_time() - cpu_start,
               "wall_seconds": time.monotonic() - wall_start, "max_rss_platform_units": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    for name in ("inventory.jsonl", "external.jsonl"):
        path = args.output / name
        summary[name] = {"sha256": sha256(path.read_bytes()).hexdigest(), "bytes": path.stat().st_size}
    pretty(args.output / "summary.json", summary)
    print(json.dumps(summary, ensure_ascii=True, sort_keys=True, indent=2))
    return 0 if completed and not failures else 1


def sysconfig_free_threaded():
    import sysconfig
    return bool(sysconfig.get_config_var("Py_GIL_DISABLED"))


if __name__ == "__main__":
    raise SystemExit(main())
