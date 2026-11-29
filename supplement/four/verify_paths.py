"""Reconstruct 950 four-product grafts and verify their shortest local flip paths.

Run with Python 3.15 and the standard library. Original HKS coefficients come
from the separately obtained, authenticated archive. The path table stores
source identities, original slots and binary move commands.
"""

import argparse
from collections import Counter, deque
import csv
from functools import cache
from hashlib import sha256
from io import StringIO
from itertools import combinations, product
import json
from pathlib import Path
import platform
import re
import sys
import time


ROOT = Path(__file__).resolve().parent
PAPER = ROOT.parents[1]
sys.path.insert(0, str(PAPER))
import replay_witnesses as reader


PATHS_SHA = "bf0d5a853fb294faea6d98b5b15e6a972f36dbef641095cede2fcd51df59421f"
COLUMNS = ("class_id", "child_TERM", "receiver_sha256", "receiver_slots",
           "donor_sha256", "donor_slots", "shortest_local_distance", "moves")
MULTIPLICATION = sum(
    1 << (81 * (3 * i + j) + 9 * (3 * j + k) + 3 * i + k)
    for i, j, k in product(range(3), repeat=3)
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_paths(path=ROOT / "paths.csv"):
    packed = path.read_bytes()
    require(sha256(packed).hexdigest() == PATHS_SHA, "Four-product path table SHA-256 mismatch")
    table = csv.DictReader(StringIO(packed.decode("ascii")), strict=True)
    require(tuple(table.fieldnames) == COLUMNS, "Four-product path columns differ")
    rows = []
    for row in table:
        require(set(row) == set(COLUMNS) and all(isinstance(v, str) for v in row.values()),
                "Malformed four-product path row")
        for key in ("class_id", "child_TERM", "receiver_sha256", "donor_sha256"):
            require(re.fullmatch("[0-9a-f]{64}", row[key]), "Invalid source or presentation digest")
        for role in ("receiver", "donor"):
            encoded = row[f"{role}_slots"].split(" ")
            require(len(encoded) == 4 and all(v.isdecimal() for v in encoded),
                    "Invalid four-product source slots")
            slots = tuple(map(int, encoded))
            require(slots == tuple(sorted(set(slots))) and all(0 <= i < 23 for i in slots),
                    "Source slots are repeated, unsorted or out of range")
            row[f"{role}_slots"] = slots
        require(row["shortest_local_distance"] in ("1", "2", "3", "4", "5"),
                "Invalid local distance")
        row["shortest_local_distance"] = int(row["shortest_local_distance"])
        moves = []
        for encoded in row["moves"].split(";"):
            fields = encoded.split(" ")
            require(len(fields) == 4 and all(v in ("0", "1", "2", "3") for v in fields),
                    "Invalid flip command")
            first, second, common, orientation = map(int, fields)
            require(0 <= first < second < 4 and common < 3 and orientation < 2,
                    "Flip command index is out of range")
            moves.append((first, second, common, orientation))
        require(len(moves) == row["shortest_local_distance"], "Wrong number of flip commands")
        row["moves"] = tuple(moves)
        rows.append(row)
    classes = [r["class_id"] for r in rows]
    require(len(rows) == len(set(classes)) == len({r["child_TERM"] for r in rows}) == 950,
            "Four-product recipe coverage differs from 950")
    require(classes == sorted(classes), "Four-product recipes are not in class order")
    return rows


def binary(terms):
    return tuple(sorted(tuple(sum((value & 1) << i for i, value in enumerate(side))
                              for side in term) for term in terms))


@cache
def rank_one(term):
    a, b, c = term
    result = 0
    for i in range(9):
        if (a >> i) & 1:
            for j in range(9):
                if (b >> j) & 1:
                    result |= c << (81 * i + 9 * j)
    return result


def partial(state):
    result = 0
    for term in state:
        result ^= rank_one(term)
    return result


def span(vectors):
    result = {0}
    for vector in vectors:
        result |= {value ^ vector for value in result}
    return frozenset(result)


def spans(state):
    return tuple(span(term[role] for term in state) for role in range(3))


def reconstruct(row, sources):
    receiver, donor = (sources[row[f"{role}_sha256"]] for role in ("receiver", "donor"))
    before, after = ([source[i] for i in row[f"{role}_slots"]]
                     for role, source in (("receiver", receiver), ("donor", donor)))
    rest = [term for i, term in enumerate(receiver) if i not in row["receiver_slots"]]
    child = rest + after
    tensor = reader.sparse_coefficients(before)
    require(any(tensor) and tensor == reader.sparse_coefficients(after),
            "Integer graft partial tensors differ or vanish")
    require(reader.sparse_coefficients(child) == reader.TARGET,
            "Child fails an integer coefficient identity")
    for scheme in (receiver, donor, child):
        require(len(scheme) == len(set(map(reader.gauge_bytes, scheme))) == 23,
                "An integer endpoint has repeated terms")
        reduced = binary(scheme)
        require(len(set(reduced)) == 23 and all(all(term) for term in reduced),
                "An endpoint loses a binary term or repeats one")
    signed = sorted(map(reader.gauge_bytes, child))
    require(reader.identity("term", signed) == row["child_TERM"], "Child TERM differs")
    require((Counter(signed) & Counter(map(reader.gauge_bytes, receiver))).total() == 19,
            "Integer graft does not have effective size four")
    source, target, background = binary(before), binary(after), binary(rest)
    require(len(background) == len(set(background)) == 19, "Invalid fixed background")
    return source, target, background


def load_endpoints(hks, rows):
    wanted = {row[f"{role}_sha256"] for row in rows for role in ("receiver", "donor")}
    sources, _, _, _ = reader.read_hks(hks, wanted)
    endpoints = [(row, *reconstruct(row, sources)) for row in rows]
    return endpoints, sources


def check_state(state, background, tensor):
    require(len(state) == len(set(state)) == 4, "Local state repeats a term")
    require(all(len(term) == 3 and all(type(v) is int and 0 < v < 512 for v in term)
                for term in state), "Invalid or zero binary factor")
    require(not set(state) & set(background), "Local term collides with fixed background")
    require(partial(state) == tensor, "Flip changes the partial tensor")
    require(partial(background + state) == MULTIPLICATION,
            "Full scheme fails a binary coefficient identity")


def apply_move(state, move):
    first, second, common, orientation = move
    require(0 <= first < second < 4 and common in range(3) and orientation in range(2),
            "Invalid flip indices")
    p, q = list(state[first]), list(state[second])
    require(p[common] == q[common], "Chosen pair has no specified common factor")
    left, right = [role for role in range(3) if role != common]
    if orientation == 0:
        p[left] ^= state[second][left]
        q[right] ^= state[first][right]
    else:
        p[right] ^= state[second][right]
        q[left] ^= state[first][left]
    fixed = [term for i, term in enumerate(state) if i not in (first, second)]
    return tuple(sorted((tuple(p), tuple(q), *fixed)))


def neighbors(state, background):
    """Enumerate ordinary flips directly, independently of the commands."""
    found = set()
    for first, second in combinations(range(4), 2):
        a, b = state[first], state[second]
        fixed = [state[i] for i in range(4) if i not in (first, second)]
        for common in range(3):
            if a[common] != b[common]:
                continue
            left, right = [role for role in range(3) if role != common]
            for retain_first in (True, False):
                x, y = list(a), list(b)
                if retain_first:
                    x[left] = a[left] ^ b[left]
                    y[right] = a[right] ^ b[right]
                else:
                    x[right] = a[right] ^ b[right]
                    y[left] = a[left] ^ b[left]
                candidate = tuple(sorted((tuple(x), tuple(y), *fixed)))
                if all(all(term) for term in candidate) and len(set(candidate)) == 4:
                    if not set(candidate) & set(background):
                        found.add(candidate)
    found.discard(state)
    return found


def shorter_path_exists(source, target, background, depth_limit):
    pending = deque([(source, 0)])
    visited = {source}
    while pending:
        state, depth = pending.popleft()
        if state == target:
            return True
        if depth < depth_limit:
            for candidate in neighbors(state, background):
                if candidate not in visited:
                    visited.add(candidate)
                    pending.append((candidate, depth + 1))
    return False


def verify_path(source, target, background, moves):
    tensor = partial(source)
    check_state(source, background, tensor)
    check_state(target, background, tensor)
    state = source
    for move in moves:
        following = apply_move(state, move)
        require(following != state and following in neighbors(state, background),
                "Certificate step is not a legal ordinary flip")
        check_state(following, background, tensor)
        state = following
    require(state == target, "Flip path does not reach the chosen child")
    require(not shorter_path_exists(source, target, background, len(moves) - 1),
            "The claimed local path is not shortest")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hks", type=Path, help="Original compressed schemes-tab.tgz archive")
    parser.add_argument("--paths", type=Path, default=ROOT / "paths.csv")
    parser.add_argument("--output", type=Path, help="Write a JSON receipt to a fresh file")
    args = parser.parse_args()
    started = time.monotonic()
    rows = read_paths(args.paths)
    endpoints, sources = load_endpoints(args.hks, rows)
    reconstruction_seconds = time.monotonic() - started
    checking_started = time.monotonic()
    distances, effective_sizes = Counter(), Counter()
    for row, source, target, background in endpoints:
        verify_path(source, target, background, row["moves"])
        distances[str(len(row["moves"]))] += 1
        effective_sizes[str(len(set(source) - set(target)))] += 1
    require(distances == {"1": 2, "2": 792, "3": 104, "4": 47, "5": 5},
            "Four-product distance distribution differs")
    require(effective_sizes == {"2": 2, "3": 22, "4": 926}, "Binary exchange sizes differ")
    require(sum(int(d) * count for d, count in distances.items()) == 2111,
            "Recorded flip step count differs")
    receipt = {
        "binary_effective_sizes": dict(sorted(effective_sizes.items())),
        "checked_recorded_steps": 2111,
        "endpoint_reconstruction_seconds": reconstruction_seconds,
        "hks_archive_sha256": reader.ARCHIVE_SHA,
        "local_distances": dict(sorted(distances.items())),
        "path_and_shortest_distance_check_seconds": time.monotonic() - checking_started,
        "paths_sha256": PATHS_SHA,
        "python_version": platform.python_version(),
        "records": len(endpoints),
        "scope": "Literal binary endpoints with the original 19 receiver terms fixed. Class identifiers refer to the recorded classification assignments.",
        "source_files": len(sources),
        "status": "PASS",
    }
    if args.output:
        with args.output.open("x", encoding="ascii") as stream:
            stream.write(json.dumps(receipt, sort_keys=True, indent=2, ensure_ascii=True) + "\n")
    print(json.dumps(receipt, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (OSError, UnicodeError, ValueError, csv.Error) as error:
        raise SystemExit(str(error)) from None
