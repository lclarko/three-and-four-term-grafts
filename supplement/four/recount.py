"""Recount the matched four-product pilot and reconstruct its fixed HKS panel.

The population tables retain the accepted classification decisions. With
--hells-bells, signatures of the 950 selected children are freshly compared
with both original reference collections and the recorded old inventory.
"""

import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
from io import BytesIO, StringIO
from math import comb
import json
from pathlib import Path
import re
import sys
import tarfile
from types import SimpleNamespace


ROOT = Path(__file__).resolve().parent
PAPER = ROOT.parents[1]
sys.path.insert(0, str(PAPER))
import replay_witnesses as reader


MANIFEST_SHA = '9bca788722783fe754ddc11ddaa89411893b0ddc43164632b9dac80dc2ac0ec4'
CLASS_COLUMNS = ('binary_class', 'parent_TERMs', 'baseline_TERMs', 'four_product_TERMs',
                 'incremental_on_panel', 'in_prior_23714', 'HKS', 'Hells_Bells')
TERM_COLUMNS = ('term_id', 'class_id', 'parent', 'k2', 'k3', 'k4')
ARITY_COLUMNS = ('k', 'indexed_subset_occurrences', 'directed_matches', 'grouped_applications',
                 'emitted_directed_occurrences', 'retained_signed_presentations', 'binary_classes')
ARITY_COUNTS = (
    (1, 46000, 752930, 0, 0, 0, 0),
    (2, 506000, 2928868, 5756, 58556, 5117, 4132),
    (3, 3542000, 11462104, 82570, 500460, 7218, 5184),
    (4, 17710000, 40621196, 659983, 2683416, 10074, 6108),
)
IDENTIFIER = re.compile(r'[0-9a-f]{64}\Z')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def identifier(value):
    require(bool(IDENTIFIER.fullmatch(value)), 'Invalid presentation or class identifier')
    return value


def read_table(path, columns, digest):
    packed = path.read_bytes()
    require(sha256(packed).hexdigest() == digest, f'{path.name} SHA-256 mismatch')
    raw = gzip.decompress(packed) if path.suffix == '.gz' else packed
    table = csv.DictReader(StringIO(raw.decode('ascii')), strict=True)
    require(tuple(table.fieldnames) == columns, f'{path.name} columns differ')
    rows = list(table)
    require(all(set(row) == set(columns) and all(isinstance(value, str) for value in row.values())
                for row in rows), f'Malformed row in {path.name}')
    return rows


def load_tables():
    packed = (ROOT / 'manifest.json').read_bytes()
    require(sha256(packed).hexdigest() == MANIFEST_SHA, 'Pilot manifest SHA-256 mismatch')
    manifest = json.loads(packed)
    require(manifest['format'] == 'clark-four-term-pilot-recount-v1', 'Unknown pilot format')
    require(manifest['hks_archive_sha256'] == reader.ARCHIVE_SHA, 'HKS identity differs')
    classes = read_table(ROOT / 'classes.csv.gz', CLASS_COLUMNS,
                         manifest['tables']['classes.csv.gz']['sha256'])
    presentations = read_table(ROOT / 'presentations.csv.gz', TERM_COLUMNS,
                               manifest['tables']['presentations.csv.gz']['sha256'])
    arities = read_table(ROOT / 'per-arity.csv', ARITY_COLUMNS,
                        manifest['tables']['per-arity.csv']['sha256'])
    return manifest, classes, presentations, arities


def recorded_sets(class_rows, presentations, arities):
    classes = {}
    for row in class_rows:
        class_id = identifier(row['binary_class'])
        require(class_id not in classes, 'Repeated pilot class')
        require(all(row[name].isdigit() for name in CLASS_COLUMNS[1:6]), 'Invalid class count')
        require(row['incremental_on_panel'] in ('0', '1')
                and row['in_prior_23714'] in ('0', '1'), 'Invalid class flag')
        require((row['HKS'], row['Hells_Bells']) in (
            ('PRESENT', 'UNASSESSED'), ('ABSENT', 'PRESENT'), ('ABSENT', 'ABSENT')),
                'Invalid reference statuses')
        classes[class_id] = row
    require(list(classes) == sorted(classes) and len(classes) == 7649, 'Pilot class inventory differs')
    terms = {}
    populations = {name: set() for name in ('P', 'B', 'Q', 'k2', 'k3')}
    counts = {name: Counter() for name in ('P', 'B', 'Q')}
    for row in presentations:
        term, class_id = identifier(row['term_id']), identifier(row['class_id'])
        require(term not in terms and class_id in classes, 'Repeated term or unknown class')
        require(all(row[name] in ('0', '1') for name in TERM_COLUMNS[2:]), 'Invalid population flag')
        require(any(row[name] == '1' for name in TERM_COLUMNS[2:]), 'Unused presentation row')
        terms[term] = class_id
        memberships = {'P': row['parent'] == '1', 'B': row['k2'] == '1' or row['k3'] == '1',
                       'Q': row['k4'] == '1', 'k2': row['k2'] == '1', 'k3': row['k3'] == '1'}
        for name, present in memberships.items():
            if present:
                populations[name].add(term)
                if name in counts:
                    counts[name][class_id] += 1
    require(list(terms) == sorted(terms), 'Presentation order differs')
    for class_id, row in classes.items():
        require([counts[name][class_id] for name in ('P', 'B', 'Q')]
                == [int(row[name]) for name in ('parent_TERMs', 'baseline_TERMs', 'four_product_TERMs')],
                'Presentation assignments do not recount class totals')
    class_sets = {name: {terms[term] for term in population} for name, population in populations.items()}
    require([(len(populations[name]), len(class_sets[name])) for name in ('P', 'B', 'Q')]
            == [(2000, 2000), (7571, 5439), (10074, 6108)], 'Population counts differ')
    baseline = class_sets['P'] | class_sets['B']
    increment = class_sets['Q'] - baseline
    require(len(class_sets['P'] & class_sets['B']) == 740 and len(baseline) == 6699
            and len(baseline | class_sets['Q']) == 7649 and len(increment) == 950,
            'Matched class-set accounting differs')
    require(increment == {c for c, row in classes.items() if row['incremental_on_panel'] == '1'},
            'Increment flags disagree with population difference')
    outside = {c for c in increment if classes[c]['in_prior_23714'] == '0'}
    dual_absent = {c for c in increment if classes[c]['HKS'] == classes[c]['Hells_Bells'] == 'ABSENT'}
    require((len(outside), len(dual_absent), len(outside & dual_absent)) == (8, 48, 7),
            'Increment comparison counts differ')
    old_absent_parents = {c for c in class_sets['P'] if classes[c]['in_prior_23714'] == '0'}
    require(len(old_absent_parents) == 81 and all(classes[c]['HKS'] == 'PRESENT' for c in old_absent_parents),
            'Original-parent comparison accounting differs')
    values = [tuple(int(row[column]) for column in ARITY_COLUMNS) for row in arities]
    require(tuple(values) == ARITY_COUNTS, 'Recorded per-arity coverage counts differ')
    for k, subsets, _, _, _, retained, nclasses in values:
        require(subsets == 2000 * comb(23, k), 'Indexed subset count differs')
        if k == 1:
            require(retained == nclasses == 0, 'Unexpected one-product output')
        else:
            name = 'Q' if k == 4 else f'k{k}'
            require((retained, nclasses) == (len(populations[name]), len(class_sets[name])),
                    'Per-arity retained output counts differ')
    return classes, terms, populations, increment


def check_panel(hks, expected):
    before = reader.authenticate_hks(hks)
    original_terms = set()
    members = set()
    with tarfile.open(hks, mode='r|gz') as archive:
        for member in archive:
            if not member.name.endswith('.tab'):
                continue
            require(member.isfile() and member.name not in members, 'Repeated or invalid HKS member')
            members.add(member.name)
            with archive.extractfile(member) as stream:
                raw = stream.read()
            scheme = reader.read_scheme(SimpleNamespace(extractfile=lambda _: BytesIO(raw)), member.name)
            original_terms.add(reader.identity('term', sorted(map(reader.gauge_bytes, scheme))))
    require(reader.binding(hks) == before, 'HKS archive changed during panel reconstruction')
    require(len(members) == 17376 and len(original_terms) == 17375, 'HKS presentation inventory differs')
    ordered = sorted(original_terms)
    require(set(ordered[:2000]) == expected, 'The selected parents are not the lowest 2000 TERM digests')
    return {'source_files': len(members), 'distinct_presentations': len(original_terms),
            'selected_presentations': 2000, 'first_term': ordered[0], 'last_term': ordered[1999],
            'next_excluded_term': ordered[2000]}


def check_selected(classes, terms, increment):
    # Import the accompanying four-product path reader without depending on cwd.
    sys.path.insert(0, str(ROOT))
    import verify_paths
    rows = verify_paths.read_paths()
    selected = {row['class_id']: row for row in rows}
    require(len(rows) == len(selected) == 950 and set(selected) == increment,
            'The selected recipes do not cover exactly the 950 incremental classes')
    for class_id, row in selected.items():
        require(terms.get(row['child_TERM']) == class_id, 'Selected child assignment differs')
    five = [row for row in rows if row['shortest_local_distance'] == 5]
    require(len(five) == 5 and all(classes[row['class_id']]['HKS'] == 'PRESENT' for row in five),
            'Distance-five reference status differs')
    new_absent = [row for row in rows if classes[row['class_id']]['in_prior_23714'] == '0'
                  and classes[row['class_id']]['HKS'] == classes[row['class_id']]['Hells_Bells'] == 'ABSENT']
    require(Counter(row['shortest_local_distance'] for row in new_absent) == {2: 5, 3: 2},
            'The seven all-comparison absences have different selected distances')
    return verify_paths, rows


def direct_absences(hks, hb, classes, rows, verifier, parents):
    wanted = {row[f'{role}_sha256'] for row in rows for role in ('receiver', 'donor')}
    sources, hks_signatures, _, _ = reader.read_hks(hks, wanted)
    source_terms = {reader.identity('term', sorted(map(reader.gauge_bytes, source)))
                    for source in sources.values()}
    require(source_terms <= parents, 'A selected recipe parent is outside the frozen panel')
    hb_signatures, _ = reader.read_hb(hb)
    old_path = PAPER / 'supplement/classes.csv.gz'
    old_packed = old_path.read_bytes()
    require(sha256(old_packed).hexdigest() == reader.CLASS_TABLE_SHA, 'Earlier class table SHA-256 differs')
    with gzip.open(BytesIO(old_packed), 'rt', encoding='ascii', newline='') as stream:
        old_rows = list(csv.DictReader(stream, strict=True))
    require(len(old_rows) == 23714 and len({r['class_id'] for r in old_rows}) == 23714,
            'Earlier class inventory differs')
    old_signatures = {identifier(row['rank_signature_sha256']) for row in old_rows}
    require(len(old_signatures) == 23714, 'Earlier signatures repeat')
    checked = Counter()
    child_signatures = set()
    for row in rows:
        receiver = sources[row['receiver_sha256']]
        donor = sources[row['donor_sha256']]
        # The independent path reader checks the signed recipe before comparison.
        verifier.reconstruct(row, sources)
        child = [term for i, term in enumerate(receiver) if i not in row['receiver_slots']]
        child.extend(donor[i] for i in row['donor_slots'])
        signature = reader.rank_signature(child)
        child_signatures.add(signature)
        record = classes[row['class_id']]
        if record['in_prior_23714'] == '0':
            require(reader.signature_sha(signature) not in old_signatures,
                    'Selected prior absence is not separated by its signature')
            checked['prior_absences'] += 1
        if record['HKS'] == record['Hells_Bells'] == 'ABSENT':
            require(signature not in hks_signatures and signature not in hb_signatures,
                    'Selected reference absence is not separated by its full signature')
            checked['dual_reference_absences'] += 1
            if record['in_prior_23714'] == '0':
                checked['all_three_absences'] += 1
    require(checked == {'prior_absences': 8, 'dual_reference_absences': 48, 'all_three_absences': 7},
            'Direct selected-absence coverage differs')
    require(len(child_signatures) == 950, 'Selected children repeat a full rank signature')
    return dict(sorted(checked.items())) | {
        'distinct_selected_full_signatures': len(child_signatures),
        'source_files_bound_to_panel': len(sources),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('hks', type=Path, help='Original compressed schemes-tab.tgz')
    parser.add_argument('--hells-bells', type=Path, help='Also compare selected witnesses with original references')
    parser.add_argument('--output', type=Path, help='Write the receipt to a fresh JSON file')
    args = parser.parse_args()
    manifest, class_rows, presentations, arities = load_tables()
    classes, terms, populations, increment = recorded_sets(class_rows, presentations, arities)
    panel = check_panel(args.hks, populations['P'])
    require(panel['first_term'] == manifest['panel']['first_term']
            and panel['last_term'] == manifest['panel']['last_term'], 'Panel endpoint metadata differs')
    verifier, rows = check_selected(classes, terms, increment)
    result = {
        'status': 'PASS', 'hks_archive_sha256': reader.ARCHIVE_SHA, 'panel': panel,
        'recorded_population_counts': manifest['populations'],
        'recorded_assignment_scope': 'Counts use the supplied accepted classification decisions; graft enumeration and the partition were not rerun.',
        'selected_recipe_coverage': 950,
    }
    if args.hells_bells:
        result['direct_selected_absence_checks'] = direct_absences(args.hks, args.hells_bells, classes, rows, verifier, populations['P'])
        result['old_inventory_comparison'] = 'Fresh child signatures compared with the 23714 recorded representative signature digests in the authenticated earlier table.'
    if args.output:
        with args.output.open('x', encoding='ascii') as stream:
            stream.write(json.dumps(result, sort_keys=True, indent=2) + '\n')
    print(json.dumps(result, sort_keys=True))


if __name__ == '__main__':
    try:
        main()
    except (OSError, UnicodeError, ValueError, csv.Error) as error:
        raise SystemExit(str(error)) from None
