"""Check the exact partition of reconstructed retained matched-panel formulas.

The caller supplies sorted binary (U,V,W) masks and freshly computed full rank
signatures for every signed TERM, with the four retained population sets.
Only positive transformations and identities from the accompanying certificate
are used to join presentations. Distinct signatures separate the representatives.
"""

import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
CERTIFICATE = HERE / "partition-members.json.gz"
CERTIFICATE_SHA256 = 'fde658acfa965a73afc7cb575dc1214c92298f8d689b27488dc3ed6cbd9e4104'
IDENTIFIER = re.compile(r"[0-9a-f]{64}\Z")
FORMAT = "clark-matched-partition-members-v1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "Duplicate membership certificate key")
        result[key] = value
    return result


def reject_constant(value):
    raise ValueError(f"Nonfinite membership certificate value {value}")


def transpose(matrix):
    return tuple(matrix[3 * c + r] for r in range(3) for c in range(3))


def multiply(a, b):
    return tuple(sum(a[3 * r + k] * b[3 * k + c] for k in range(3)) & 1
                 for r in range(3) for c in range(3))


def determinant(matrix):
    a, b, c, d, e, f, g, h, i = matrix
    return (a * (e * i ^ f * h)
            ^ b * (d * i ^ f * g)
            ^ c * (d * h ^ e * g)) & 1


def trace_terms(terms):
    def matrix(mask):
        return tuple(mask >> i & 1 for i in range(9))
    return tuple((matrix(u), matrix(v), transpose(matrix(w))) for u, v, w in terms)


def verify_witness(source, target, witness):
    require(set(witness) == {"factor_order", "source_search_order",
                            "term_mapping_in_search_order", "witness_matrices_U_V_W"},
            "Unexpected symmetry witness fields")
    order = witness["factor_order"]
    source_order = witness["source_search_order"]
    target_order = witness["term_mapping_in_search_order"]
    require(isinstance(order, list) and all(type(v) is int for v in order)
            and sorted(order) == [0, 1, 2], "Invalid factor permutation")
    for indices in (source_order, target_order):
        require(isinstance(indices, list) and all(type(v) is int for v in indices)
                and sorted(indices) == list(range(23)), "Invalid term bijection")
    nested = witness["witness_matrices_U_V_W"]
    require(isinstance(nested, list) and len(nested) == 3
            and all(isinstance(m, list) and len(m) == 3
                    and all(isinstance(row, list) and len(row) == 3 for row in m)
                    for m in nested), "Invalid basis matrix shape")
    matrices = tuple(tuple(value for row in matrix for value in row) for matrix in nested)
    require(all(type(v) is int and v in (0, 1) for m in matrices for v in m),
            "Nonbinary basis matrix")
    require(all(determinant(m) == 1 for m in matrices), "Singular basis matrix")
    first, second = trace_terms(source), trace_terms(target)
    odd = sum(order[i] > order[j] for i, j in combinations(range(3), 2)) & 1
    transformed = [tuple(transpose(t[k]) if odd else t[k] for k in order) for t in first]
    for i, j in zip(source_order, target_order, strict=True):
        for k in range(3):
            require(multiply(matrices[k], transformed[i][k])
                    == multiply(second[j][k], matrices[(k + 1) % 3]),
                    "Membership symmetry coefficient relation failed")
    return 621


def load_certificate():
    raw = CERTIFICATE.read_bytes()
    require(sha256(raw).hexdigest() == CERTIFICATE_SHA256,
            "Membership certificate SHA-256 mismatch")
    value = json.loads(gzip.decompress(raw).decode("ascii"),
                       object_pairs_hook=unique_object, parse_constant=reject_constant)
    require(isinstance(value, dict) and set(value) == {"format", "representatives", "memberships"}
            and value["format"] == FORMAT, "Invalid membership certificate format")
    return value


def verify_partition(payloads_by_TERM, fresh_signature_by_TERM, population_sets):
    """Return verified class sets after checking every positive assignment.

    Payloads use sorted triples of nine-bit masks in input-A, input-B, output
    order. Signatures are the freshly recomputed complete single/pair rank
    signatures used in the manuscript. No recorded class identifiers are read.
    """
    require(set(population_sets) == {"parent", "k2", "k3", "k4"},
            "Unexpected retained population keys")
    terms = set(payloads_by_TERM)
    require(terms == set(fresh_signature_by_TERM)
            == set.union(*(set(population_sets[k]) for k in population_sets)),
            "Reconstructed formula, signature and population coverage differs")
    require(len(terms) == 12239, "Wrong reconstructed retained population")
    for term, value in payloads_by_TERM.items():
        require(isinstance(term, str) and IDENTIFIER.fullmatch(term), "Invalid signed TERM")
        require(isinstance(value, tuple) and value == tuple(sorted(value))
                and len(value) == len(set(value)) == 23
                and all(isinstance(t, tuple) and len(t) == 3
                        and all(type(v) is int and 0 < v < 512 for v in t) for t in value),
                "Invalid binary presentation")
    certificate = load_certificate()
    representatives = certificate["representatives"]
    require(isinstance(representatives, list) and representatives == sorted(set(representatives))
            and set(representatives) <= terms, "Invalid representative inventory")
    require(len(representatives) == 7649, "Wrong representative population")
    representative_signatures = [fresh_signature_by_TERM[t] for t in representatives]
    require(len(set(representative_signatures)) == len(representatives),
            "Representatives are not separated by full signatures")
    representative_set = set(representatives)
    assignments = {term: term for term in representatives}
    equalities = transformations = equations = 0
    records = certificate["memberships"]
    require(isinstance(records, list) and len(records) == 4590, "Wrong membership count")
    previous = ""
    for record in records:
        require(isinstance(record, dict), "Invalid membership record")
        kind = record.get("kind")
        fields = {"member", "representative", "kind"}
        if kind == "symmetry":
            fields.add("witness")
        require(set(record) == fields and kind in {"binary-equality", "symmetry"},
                "Invalid membership record fields")
        member, representative = record["member"], record["representative"]
        require(isinstance(member, str) and previous < member and member in terms
                and member not in assignments, "Repeated or invalid membership")
        require(representative in representative_set and representative < member,
                "Membership target is not the least signed TERM representative")
        require(fresh_signature_by_TERM[member] == fresh_signature_by_TERM[representative],
                "Membership signature differs from representative")
        source, target = payloads_by_TERM[member], payloads_by_TERM[representative]
        if kind == "binary-equality":
            require(source == target, "False binary equality")
            equalities += 1
        else:
            require(source != target, "Symmetry record encodes a literal binary equality")
            equations += verify_witness(source, target, record["witness"])
            transformations += 1
        assignments[member] = representative
        previous = member
    require(set(assignments) == terms, "Membership evidence omits retained formulas")
    require(equalities == 3745 and transformations == 845 and equations == 524745,
            "Positive membership category counts differ")
    baseline = set.union(*(set(population_sets[k]) for k in ("parent", "k2", "k3")))
    baseline_classes = {assignments[t] for t in baseline}
    all_classes = set(assignments.values())
    extra = all_classes - baseline_classes
    require(len(baseline) == 9297 and len(baseline_classes) == 6699
            and len(all_classes) == 7649 and len(extra) == 950,
            "Derived exact matched-panel counts differ")
    return {
        "complete_partition_verified": True,
        "presentations": len(terms),
        "representatives": len(representatives),
        "positive_memberships": len(records),
        "binary_equalities": equalities,
        "symmetry_memberships": transformations,
        "membership_scalar_equations": equations,
        "baseline_presentations": len(baseline),
        "baseline_classes": len(baseline_classes),
        "combined_classes": len(all_classes),
        "additional_classes": len(extra),
        "class_by_term": assignments,
    }
