"""Rebuild 533 effective-three grafts from the original HKS archive.

Standard library only. Keep this script, replay_example.py, hks_witnesses.csv
and optionally supplement/ together. No SMRT installation or network is used.

python -B replay_witnesses.py HKS.tgz --hells-bells PATH/algorithms/hells_bells/333

The table selects the first effective-three group by digest within the HKS
campaign bd3632750b7f43615a3d150a246a9ae2976287bd3a65dfa2d2e4f0510dd39b67,
then its first eligible donor in authenticated member order. Parent indices
refer only to that campaign. File-byte digests identify the original HKS tables,
and slots retain their original order. The documented example's group and donor
are retained explicitly. --write-witness-map writes the original filenames and
slots after verification, using the lexicographically least name for duplicate
files with identical bytes.

The full single/pair rank signature rejects de Groote-F2 equivalence. Different
signatures prove separation; equal signatures would require another check.
This replay checks the 533 constructions, their mutual separation and HKS
absence afresh; --hells-bells also checks that named reference from raw files.
With supplement/historical-recipes.json.gz present, the replay also rebuilds
every historical child from its original HKS parents and compares complete
signatures directly. The historical presentation inventory is authenticated
through the supplied tables. --witnesses-only selects the shorter witness and
reference checks, including with earlier supplements that provide only their
recorded-signature comparison. The full replay requires the recipe file.
"""

import argparse
from collections import Counter
import csv
from functools import lru_cache
import gzip
from hashlib import file_digest, sha1, sha256
from io import BytesIO, StringIO
from itertools import combinations, permutations, product
import json
from pathlib import Path
import stat
import tarfile
from types import SimpleNamespace

from replay_example import ARCHIVE_SHA, CHILD_TERM, coefficients, gauge_bytes, identity, read_scheme, require


WITNESSES_SHA = "96542416b6e061cc4a18427f0e5721bed742c8e553d4fb6d05dcba7c13522786"
CLASS_TABLE_SHA = "338b581ad8b21946b4030045afc24ae995c39415526f50fb0aaed7c63ce7c661"
TERM_TABLE_SHA = "353ba995acb57436479d633777c0b6c995fd8b73c142e7ba4c7b48e993beeb32"
HISTORICAL_SOURCE_SHA = "4f2d2d29fa641f640481fb7cd75ae21ef84375c32280d1f74eb6f5f688668488"
HISTORICAL_RECIPES_SHA = "c052e3988801a6af082283b8042d51da923e88ada9848ec776ac94a51deb1cd1"
HB_TREE = "702e796f9a2f10d699f6e062819da1e0f6e67b9a"
HB_FILES = 15_316
HB_BYTES = 20_254_969
COLUMNS = (
    "expected_term", "receiver_slots", "donor_slots",
    "provenance_group", "receiver_parent", "donor_parent", "receiver_sha256", "donor_sha256",
)
TARGET = tuple(
    int(a % 3 == b // 3 and c == 3 * (a // 3) + b % 3)
    for a, b, c in product(range(9), repeat=3)
)


def valid_id(value):
    return len(value) == 64 and set(value) <= set("0123456789abcdef")


def read_witnesses(path):
    packed = path.read_bytes()
    require(sha256(packed).hexdigest() == WITNESSES_SHA, "Witness table SHA-256 mismatch")
    reader = csv.DictReader(StringIO(packed.decode("ascii")), strict=True)
    require(tuple(reader.fieldnames) == COLUMNS, "Witness columns differ")
    rows = list(reader)
    ids = [row["expected_term"] for row in rows]
    require(len(rows) == 533 and ids == sorted(set(ids)), "Expected 533 distinct sorted TERMs")
    for row in rows:
        require(set(row) == set(COLUMNS) and all(isinstance(v, str) for v in row.values()),
                "Malformed witness row")
        for field in ("expected_term", "provenance_group", "receiver_sha256", "donor_sha256"):
            require(valid_id(row[field]), f"Malformed {field}")
        for field in ("receiver_slots", "donor_slots"):
            slots = tuple(map(int, row[field].split(" ")))
            require(len(slots) == 3 and tuple(sorted(set(slots))) == slots
                    and all(0 <= slot < 23 for slot in slots), "Invalid original term slots")
            row[field] = slots
        for field in ("receiver_parent", "donor_parent"):
            require(row[field].isdigit(), "Invalid campaign parent index")
    return rows


def rank_table():
    # The span of three binary rows has 2**rank elements; enumerate all eight
    # sums directly, independently of the production Gaussian-elimination code.
    result = []
    for matrix in range(512):
        a, b, c = (matrix >> shift & 7 for shift in (0, 3, 6))
        span = {0, a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c}
        result.append(len(span).bit_length() - 1)
    return tuple(result)


RANK = rank_table()
ROLE_MAPS = tuple(
    bytes(16 * triple[order[0]] + 4 * triple[order[1]] + triple[order[2]]
          for triple in product(range(4), repeat=3)) + bytes(range(64, 256))
    for order in permutations(range(3))
)


def rank_signature(terms):
    """Full canonical multisets: 23 single and 253 XOR-pair rank triples.

    Each triple is encoded as 16*rU+4*rV+rW, preserving lexicographic order.
    The 276-byte value is complete, not a hash. Simultaneously permute the
    roles of both multisets before choosing their lexicographic minimum.
    Transposing W to trace coordinates does not change any matrix/XOR rank.
    """
    require(len(terms) == 23, "Rank signature needs 23 terms")
    masks = [tuple(sum((x & 1) << i for i, x in enumerate(side)) for side in term)
             for term in terms]
    singles = bytes(16 * RANK[a] + 4 * RANK[b] + RANK[c] for a, b, c in masks)
    pairs = bytes(
        16 * RANK[a[0] ^ b[0]] + 4 * RANK[a[1] ^ b[1]] + RANK[a[2] ^ b[2]]
        for a, b in combinations(masks, 2)
    )
    return min(bytes(sorted(singles.translate(order))) + bytes(sorted(pairs.translate(order)))
               for order in ROLE_MAPS)


def signature_sha(signature):
    def triples(values):
        return [(value // 16, value // 4 % 4, value % 4) for value in values]
    encoded = json.dumps((triples(signature[:23]), triples(signature[23:])),
                         separators=(",", ":")).encode("ascii")
    return sha256(encoded).hexdigest()


def binding(path):
    value = path.stat()
    return (value.st_dev, value.st_ino, value.st_size, value.st_mtime_ns, value.st_ctime_ns)


def authenticate_hks(path):
    before = binding(path)
    with path.open("rb") as stream:
        require(file_digest(stream, "sha256").hexdigest() == ARCHIVE_SHA,
                "HKS archive SHA-256 mismatch")
    require(binding(path) == before, "HKS archive changed during authentication")
    return before


def sparse_coefficients(terms):
    """All 729 integer coordinates, visiting nonzero coefficient products."""
    result = [0] * 729
    for term in terms:
        left, right, output = [tuple((i, x) for i, x in enumerate(side) if x)
                               for side in term]
        for i, a in left:
            for j, b in right:
                for k, c in output:
                    result[81 * i + 9 * j + k] += a * b * c
    return tuple(result)


def read_historical_recipes(path, supplement):
    packed = path.read_bytes()
    require(sha256(packed).hexdigest() == HISTORICAL_RECIPES_SHA,
            "Historical recipes SHA-256 mismatch")
    value = json.loads(gzip.decompress(packed).decode("ascii"))
    require(set(value) == {"format", "hks_archive_sha256", "historical_grafts_sha256",
                           "parents", "recipes"}, "Historical recipe fields differ")
    require(value["format"] == "smrt-historical-graft-recipes-v2"
            and value["hks_archive_sha256"] == ARCHIVE_SHA
            and value["historical_grafts_sha256"] == HISTORICAL_SOURCE_SHA,
            "Historical recipe authority differs")
    parents, rows = value["parents"], value["recipes"]
    require(isinstance(parents, list) and isinstance(rows, list), "Invalid recipe arrays")
    require(all(isinstance(value, str) and valid_id(value) for value in parents),
            "Invalid historical parent binding")
    require(len(parents) == 15_449 and parents == sorted(set(parents)),
            "Historical parent inventory differs")
    require(len(rows) == 68_046, "Historical recipe count differs")
    used = set()
    for row in rows:
        require(isinstance(row, list) and len(row) == 5 and valid_id(row[0]),
                "Malformed historical recipe")
        for parent, slots in ((row[1], row[2]), (row[3], row[4])):
            require(type(parent) is int and 0 <= parent < len(parents),
                    "Historical parent index differs")
            require(isinstance(slots, list) and len(slots) == 2
                    and all(type(slot) is int and 0 <= slot < 23 for slot in slots)
                    and slots == sorted(set(slots)), "Invalid historical slots")
            used.add(parent)
    require(used == set(range(len(parents))), "Unused historical parent binding")
    ids = [row[0] for row in rows]
    require(ids == sorted(set(ids)), "Historical recipes must have unique sorted TERMs")
    packed_terms = (supplement / "terms.csv.gz").read_bytes()
    require(sha256(packed_terms).hexdigest() == TERM_TABLE_SHA,
            "Supplement term table SHA-256 mismatch")
    with gzip.open(BytesIO(packed_terms), "rt", encoding="ascii", newline="") as stream:
        population = {row["term_id"] for row in csv.DictReader(stream, strict=True)
                      if row["hks_k_le_2"] == "1"}
    require(set(ids) == population, "Historical recipe/output-table coverage differs")
    return parents, rows


def worked_signature(path, rows):
    row = next(row for row in rows if row["expected_term"] == CHILD_TERM)
    wanted = {row[f"{role}_sha256"] for role in ("receiver", "donor")}
    sources = {}
    before = authenticate_hks(path)
    with tarfile.open(path, mode="r|gz") as archive:
        for member in archive:
            if not member.name.endswith(".tab"):
                continue
            require(member.isfile(), "Non-file worked-example source")
            with archive.extractfile(member) as stream:
                raw = stream.read()
            digest = sha256(raw).hexdigest()
            if digest in wanted:
                source = read_scheme(
                    SimpleNamespace(extractfile=lambda _: BytesIO(raw)), member.name)
                require(sources.get(digest, source) == source, "Conflicting original source bytes")
                sources[digest] = source
            if set(sources) == wanted:
                break
    require(set(sources) == set(wanted) and binding(path) == before,
            "Worked-example source inventory differs or changed")
    receiver, donor = (sources[row[f"{role}_sha256"]] for role in ("receiver", "donor"))
    child = [term for i, term in enumerate(receiver) if i not in row["receiver_slots"]]
    child.extend(donor[i] for i in row["donor_slots"])
    require(identity("term", sorted(map(gauge_bytes, child))) == CHILD_TERM
            and sparse_coefficients(child) == TARGET, "Worked-example reconstruction differs")
    return rank_signature(child)


def read_hks(path, wanted, example_signature=None):
    """Hash once, then decompress sequentially once, avoiding random gzip seeks."""
    before = authenticate_hks(path)
    sources, signatures, members, compatible, filenames = {}, set(), set(), {}, {}
    with tarfile.open(path, mode="r|gz") as archive:
        for member in archive:
            if not member.name.endswith(".tab"):
                continue
            require(member.isfile() and member.name not in members, "Duplicate/non-file HKS table")
            members.add(member.name)
            with archive.extractfile(member) as stream:
                raw = stream.read()
            source = read_scheme(SimpleNamespace(extractfile=lambda _: BytesIO(raw)), member.name)
            signature = rank_signature(source)
            signatures.add(signature)
            if example_signature is not None and signature[:23] == example_signature[:23]:
                term = identity("term", sorted(map(gauge_bytes, source)))
                compatible[term] = signature == example_signature
            digest = sha256(raw).hexdigest()
            if digest in wanted:
                require(sparse_coefficients(source) == TARGET,
                        f"Parent fails integer tensor check: {member.name}")
                require(sources.get(digest, source) == source, "Conflicting original source bytes")
                sources[digest] = source
                filenames[digest] = min(member.name, filenames.get(digest, member.name))
    require(len(members) == 17_376, "HKS table count differs")
    require(set(sources) == set(wanted), "Missing witness parent source")
    require(binding(path) == before, "HKS archive changed during replay")
    print(f"PASS: authenticated {len(members):,} original HKS tables; checked {len(sources):,} used parents.", flush=True)
    return sources, signatures, compatible, filenames


def parse_hb(raw):
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == 29 and lines[9] == lines[19] == "#", "Hell's Bells block grammar")
    blocks = []
    for offset in (0, 10, 20):
        block = [tuple(map(int, line.split())) for line in lines[offset:offset + 9]]
        require(all(len(row) == 23 and set(row) <= {-1, 0, 1} for row in block),
                "Hell's Bells ternary block dimensions")
        blocks.append(block)
    terms = [tuple(tuple(block[row][column] for row in range(9)) for block in blocks)
             for column in range(23)]
    require(all(any(side) for term in terms for side in term), "Hell's Bells inactive factor")
    return terms


def git_hash(kind, raw):
    return sha1(f"{kind} {len(raw)}\0".encode("ascii") + raw).digest()


def read_hb(root, example_signature=None):
    """Authenticate a flat working directory; no Git commands, config or hooks.

    Reconstruct each blob ID and the complete 100644 Git tree from source
    filenames and contents. The pinned subtree is sufficient: no repository
    metadata, executable source, or download mechanism is needed.
    """
    require(root.is_dir() and not root.is_symlink(), "Hell's Bells root must be a real directory")
    paths = sorted(root.iterdir(), key=lambda path: path.name.encode("ascii"))
    require(len(paths) == HB_FILES, "Hell's Bells file count differs")
    tree, signatures, total, compatible = bytearray(), set(), 0, {}
    for path in paths:
        require(stat.S_ISREG(path.lstat().st_mode), "Hell's Bells entry must be a regular file")
        before = binding(path)
        raw = path.read_bytes()
        require(binding(path) == before, "Hell's Bells source changed during read")
        total += len(raw)
        tree.extend(b"100644 " + path.name.encode("ascii") + b"\0" + git_hash("blob", raw))
        source = parse_hb(raw)
        signature = rank_signature(source)
        signatures.add(signature)
        if example_signature is not None and signature[:23] == example_signature[:23]:
            term = identity("term", sorted(map(gauge_bytes, source)))
            compatible[term] = signature == example_signature
    require(total == HB_BYTES and git_hash("tree", tree).hex() == HB_TREE,
            "Hell's Bells pinned Git subtree mismatch")
    require(paths == sorted(root.iterdir(), key=lambda path: path.name.encode("ascii")),
            "Hell's Bells directory inventory changed")
    print(f"PASS: authenticated {len(paths):,} Hell's Bells files; reconstructed Git tree {HB_TREE}.", flush=True)
    return signatures, compatible


def compare_supplement(root, expected, signatures, historical_checked=False):
    path = root / "classes.csv.gz"
    packed = path.read_bytes()
    require(sha256(packed).hexdigest() == CLASS_TABLE_SHA, "Supplement class table SHA-256 mismatch")
    with gzip.open(BytesIO(packed), "rt", encoding="ascii", newline="") as stream:
        rows = list(csv.DictReader(stream, strict=True))
    ids = [row["class_id"] for row in rows]
    require(len(rows) == 23_714 and ids == sorted(set(ids)), "Supplement class inventory differs")
    selected = {row["class_id"] for row in rows
                if row["hks_k_le_2"] == "0" and row["hks_k_3"] == "1"
                and row["hks_status"] == row["hells_bells_status"] == "ABSENT"}
    require(selected == expected, "Witness set differs from same-parent new dual-absent class set")
    historical = {row["rank_signature_sha256"] for row in rows if row["hks_k_le_2"] == "1"}
    require(sum(row["hks_k_le_2"] == "1" for row in rows) == 18_835,
            "Historical representative count differs")
    for row in rows:
        require(valid_id(row["rank_signature_sha256"]), "Invalid inherited rank-signature digest")
        if row["class_id"] in signatures:
            fresh = signature_sha(signatures[row["class_id"]])
            require(fresh == row["rank_signature_sha256"], "Fresh child rank-signature digest differs")
            require(fresh not in historical, "Historical signature cannot certify separation")
    print("PASS: witness IDs equal the supplement's 533 same-parent new dual-absent IDs.", flush=True)
    print("PASS: all 533 fresh signature digests match; disjoint from 18,835 inherited historical representative digests.", flush=True)
    if historical_checked:
        print("INHERITED: full historical partition and presentation-to-class assignments.", flush=True)
    else:
        print("INHERITED: historical signatures and class decisions; the historical corpus was not replayed.", flush=True)


def compare_historical(parents, rows, sources, signatures):
    parent_schemes = [sources[digest] for digest in parents]
    cached_gauge = lru_cache(maxsize=65_536)(gauge_bytes)
    historical_signatures = set()
    witness_signatures = set(signatures.values())
    reconstructed = set()
    for expected, receiver_index, removed, donor_index, added in rows:
        receiver, donor = parent_schemes[receiver_index], parent_schemes[donor_index]
        before, after = ([source[i] for i in slots]
                         for source, slots in ((receiver, removed), (donor, added)))
        partial = sparse_coefficients(before)
        require(any(partial) and partial == sparse_coefficients(after),
                "Historical partial tensors differ or vanish")
        child = [term for i, term in enumerate(receiver) if i not in removed] + after
        blocks = [cached_gauge(term) for term in child]
        require(len(set(blocks)) == 23, "Historical child has repeated terms")
        require(identity("term", sorted(blocks)) == expected,
                f"Historical child TERM differs: {expected}")
        reconstructed.add(expected)
        signature = rank_signature(child)
        require(signature not in witness_signatures,
                f"Historical signature cannot separate a published witness: {expected}")
        historical_signatures.add(signature)
    require(len(reconstructed) == 68_046 and len(historical_signatures) == 18_835,
            "Reconstructed historical population or signature count differs")
    print("PASS: reconstructed 68,046 historical children from original HKS parents;", flush=True)
    print("      checked each equal nonzero partial tensor and expected canonical TERM.", flush=True)
    print("PASS: 18,835 distinct full historical signatures; zero matches with the 533 witness signatures.", flush=True)
    return historical_signatures


def compare_worked_example(population, compatible, expected):
    singles, complete = len(compatible), sum(compatible.values())
    require(singles == expected and complete == 0,
            f"Worked-example {population} compatibility counts differ")
    print(f"PASS: worked-example {population}: {singles} single-term matches; "
          "zero complete-signature matches.", flush=True)


def write_witness_map(path, rows, filenames):
    columns = ("expected_term", "receiver_member", "receiver_slots", "donor_member", "donor_slots",
               "receiver_sha256", "donor_sha256")
    output = StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        mapped = {"expected_term": row["expected_term"]}
        for role in ("receiver", "donor"):
            digest = row[role + "_sha256"]
            mapped[role + "_member"] = filenames[digest]
            mapped[role + "_slots"] = " ".join(map(str, row[role + "_slots"]))
            mapped[role + "_sha256"] = digest
        writer.writerow(mapped)
    with path.open("x", encoding="ascii", newline="") as stream:
        stream.write(output.getvalue())
    print(f"PASS: wrote 533 verified witness source-file recipes to {path}.", flush=True)


def replay(args):
    if args.write_witness_map is not None:
        require(not args.write_witness_map.exists(), "Witness-map output already exists")
    rows = read_witnesses(args.witnesses)
    historical_parents, historical_rows = [], []
    if not args.witnesses_only:
        require(args.historical_recipes.is_file(),
                "Historical recipes are absent; supply --historical-recipes or select --witnesses-only")
        historical_parents, historical_rows = read_historical_recipes(
            args.historical_recipes, args.supplement)
    wanted = {row[f"{role}_sha256"] for row in rows for role in ("receiver", "donor")}
    wanted.update(historical_parents)
    example_signature = worked_signature(args.hks_archive, rows) if historical_rows else None
    sources, hks_signatures, hks_compatible, filenames = read_hks(
        args.hks_archive, wanted, example_signature)
    signatures = {}
    for row in rows:
        receiver, donor = (sources[row[f"{role}_sha256"]] for role in ("receiver", "donor"))
        removed, inserted = row["receiver_slots"], row["donor_slots"]
        before, after = ([source[i] for i in slots]
                         for source, slots in ((receiver, removed), (donor, inserted)))
        partial = coefficients(before)
        require(any(partial) and partial == coefficients(after), "Partial tensors differ or vanish")
        child = [term for i, term in enumerate(receiver) if i not in removed] + after
        child_ids = list(map(gauge_bytes, child))
        require(len(child_ids) == len(set(child_ids)) == 23, "Child must have 23 unique active terms")
        common = (Counter(map(gauge_bytes, receiver)) & Counter(child_ids)).total()
        require(common == 20, "Effective graft size differs from three")
        term = identity("term", sorted(child_ids))
        require(term == row["expected_term"], "Child canonical TERM differs")
        require(coefficients(child) == TARGET, f"Child {term} fails integer tensor check")
        signature = rank_signature(child)
        require(signature not in signatures.values(), "Rank signatures do not certify mutual separation")
        require(signature not in hks_signatures, "Rank signature does not certify HKS absence")
        signatures[term] = signature
    if example_signature is not None:
        require(signatures[CHILD_TERM] == example_signature,
                "Worked-example signature differs from full witness replay")
    print("PASS: all 533 children have identical nonzero partial tensors, effective size 3,", flush=True)
    print("      23 unique active terms, their expected canonical TERM, and all 729 integer equations.", flush=True)
    print("PASS: full rank signatures separate every pair of children and every child from original HKS.", flush=True)
    if args.hells_bells is not None:
        hb_signatures, hb_compatible = read_hb(args.hells_bells, example_signature)
        require(not set(signatures.values()) & hb_signatures,
                "Rank signatures do not certify Hell's Bells absence")
        print("PASS: full rank signatures separate all 533 children from the pinned Hell's Bells corpus.", flush=True)
    else:
        print("NOT CHECKED: Hell's Bells absence (supply --hells-bells).", flush=True)
    if historical_rows:
        historical_signatures = compare_historical(historical_parents, historical_rows, sources, signatures)
        historical_compatible = {
            signature: signature == example_signature for signature in historical_signatures
            if signature[:23] == example_signature[:23]
        }
        compare_worked_example("historical class signatures", historical_compatible, 160)
        compare_worked_example("HKS presentations", hks_compatible, 71)
        if args.hells_bells is not None:
            compare_worked_example("Hell's Bells presentations", hb_compatible, 18)
    if args.supplement.is_dir():
        compare_supplement(args.supplement, set(signatures), signatures, bool(historical_rows))
    else:
        require(not args.supplement_explicit, "Requested supplement directory is absent")
        print("NOT CHECKED: supplement linkage and inherited historical signature separation.", flush=True)
    if args.write_witness_map is not None:
        write_witness_map(args.write_witness_map, rows, filenames)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hks_archive", type=Path)
    parser.add_argument("--hells-bells", type=Path, help="Flat pinned algorithms/hells_bells/333 directory")
    parser.add_argument("--witnesses", type=Path, default=Path(__file__).with_name("hks_witnesses.csv"))
    parser.add_argument("--supplement", type=Path, help="Optional compact supplement directory")
    parser.add_argument("--write-witness-map", type=Path,
                        help="Write a new CSV of the 533 original source filenames and zero-based slots")
    historical = parser.add_mutually_exclusive_group()
    historical.add_argument("--historical-recipes", type=Path,
                            help="Authenticated compact historical recipes")
    historical.add_argument("--witnesses-only", action="store_true",
                            help="Run the 533-witness checks without historical reconstruction")
    args = parser.parse_args()
    args.supplement_explicit = args.supplement is not None
    if args.supplement is None:
        args.supplement = Path(__file__).with_name("supplement")
    if args.historical_recipes is None:
        args.historical_recipes = args.supplement / "historical-recipes.json.gz"
    replay(args)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, csv.Error, tarfile.TarError, KeyError) as error:
        raise SystemExit(f"Replay failed: {error}") from None
