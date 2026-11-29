"""Reference/metadata adapters only; no AB1 parsing or candidate classification."""
import csv

ACCESSIONS = ('NC_012920.1', 'NC_006927.1')
TARGETS = {8592: ('G', 'A'), 8595: ('C', 'T'), 8599: ('C', 'T')}
COMPLEMENT = str.maketrans('ACGTN-', 'TGCAN-')
TRACY_HEADERS = {
    'NC_012920.1': 'NC_012920.1 Homo sapiens mitochondrion complete genome',
    'NC_006927.1': 'NC_006927.1 Megaptera novaeangliae mitochondrion complete genome',
}


def reference(path):
    lines = path.read_text().splitlines()
    if not lines or not lines[0].startswith('>') or sum(s.startswith('>') for s in lines) != 1:
        raise ValueError('Exactly one locked reference record required')
    return lines[0][1:], ''.join(lines[1:]).upper()


def accession(label, expected, exact_header):
    if expected not in ACCESSIONS or label not in (expected, exact_header, TRACY_HEADERS[expected]):
        raise ValueError('Unrecognized reference identity; no heuristic fallback')
    if exact_header.split()[0] != expected:
        raise ValueError('Reference header disagrees with accession')
    return expected


def local_to_full(position):
    if type(position) is not int or not 1 <= position <= 500:
        raise ValueError('Published local coordinate outside 1..500')
    return position + 15489


def full_to_local(position):
    if type(position) is not int or not 15490 <= position <= 15989:
        raise ValueError('Full coordinate outside supplied short reference')
    return position - 15489


def plus_base(base, strand):
    if base not in 'ACGT' or len(base) != 1 or strand not in ('+', '-'):
        raise ValueError('Explicit unambiguous nucleotide and strand required')
    return base if strand == '+' else base.translate(COMPLEMENT)


def castillo_condition_map(design_path):
    rows = list(csv.DictReader(design_path.read_text().splitlines(), delimiter='\t'))
    result = {}
    for row in rows:
        key = row['ab1_filename']
        if key in result:
            raise ValueError('Duplicate trace mapping')
        result[key] = (row['condition_id'], int(row['replicate']), row['control_status'])
    if len(result) != 102 or len({x[0] for x in result.values()}) != 34:
        raise ValueError('Unexpected Castillo population')
    if any(sorted(v[1] for v in result.values() if v[0] == c) != [1, 2, 3]
           for c in {v[0] for v in result.values()}):
        raise ValueError('Expected three unique replicates per condition')
    return result


def published_events(path):
    rows = list(csv.reader(path.read_text().splitlines(), delimiter='\t'))
    keys = [(s, t, local_to_full(int(p))) for s, t, p in rows]
    if len(keys) != len(set(keys)):
        raise ValueError('Duplicate published event')
    return keys


def tracy_covered_positions(obj, allele, full_reference, expected, exact_header):
    """Native JSON mapping with the pinned 50/50 trace-end exclusions, not Q-callability.

    JSON refNpos is one-based; reverse alignments are reverse-complemented
    before walking ascending reference coordinates. No gap interpolation.
    """
    if allele not in (1, 2):
        raise ValueError('Allele index must be one or two')
    prefix = 'ref' + str(allele)
    accession(obj[prefix+'chr'], expected, exact_header)
    r, q = obj[prefix+'align'], obj['alt'+str(allele)+'align']
    strand = obj[prefix+'forward']
    if strand not in (0, 1) or len(r) != len(q) or not r:
        raise ValueError('Malformed native alignment')
    if strand == 0:
        r, q = r.translate(COMPLEMENT)[::-1], q.translate(COMPLEMENT)[::-1]
    pos = obj[prefix+'pos']
    if type(pos) is not int or pos < 1:
        raise ValueError('Invalid native coordinate')
    ungapped = r.replace('-', '')
    if full_reference[pos-1:pos-1+len(ungapped)] != ungapped:
        raise ValueError('Alignment reference differs from locked reference')
    total, qi, covered = len(q.replace('-', '')), 0, set()
    for rb, qb in zip(r, q):
        if rb in 'ACGT' and qb in 'ACGT' and 50 <= qi < total-50:
            covered.add(pos)
        if rb != '-':
            pos += 1
        if qb != '-':
            qi += 1
    return covered


def condition_status(evaluable, recovered):
    """Three replicates by three fixed sites; missing evidence is never negative."""
    if len(evaluable) != 3 or len(recovered) != 3 or any(len(x) != 3 for x in evaluable+recovered):
        raise ValueError('Expected 3 by 3 trace/site matrices')
    if any(type(x) is not bool for row in evaluable+recovered for x in row):
        raise ValueError('Explicit booleans required')
    if not all(x for row in evaluable for x in row):
        return 'NOT_EVALUABLE'
    return 'RECOVERED' if any(sum(row[s] for row in recovered) >= 2 for s in range(3)) else 'NOT_RECOVERED'
