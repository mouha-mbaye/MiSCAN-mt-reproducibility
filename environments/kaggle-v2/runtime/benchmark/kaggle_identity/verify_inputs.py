import csv, hashlib, json, subprocess
from pathlib import Path
BUNDLE = Path(__file__).resolve().parent

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def table(path):
    with Path(path).open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows):
    if not rows:
        raise ValueError('Empty output table without schema')
    with Path(path).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)


def check_version(binary, expected='2.31-r1302'):
    observed = subprocess.check_output([str(binary), '--version'], text=True).strip()
    if observed != expected:
        raise ValueError('minimap2 version mismatch: ' + observed)
    return observed


def software(minimap2, rscript, reference_root, bundle=BUNDLE):
    contract = json.loads((Path(bundle) / 'scientific_contract.json').read_text())
    version = check_version(minimap2, contract['minimap2_version'])
    binary_sha = sha(minimap2)
    if binary_sha != contract['minimap2_binary_sha256']:
        raise ValueError('Verified minimap2 executable SHA mismatch')
    r_version = subprocess.check_output([str(rscript), '-e', 'cat(as.character(getRversion()))'], text=True).strip()
    dplyr = subprocess.check_output([str(rscript), '-e', 'cat(as.character(packageVersion("dplyr")))'], text=True).strip()
    if r_version != '4.5.1' or dplyr != '1.1.4':
        raise ValueError('R/dplyr must match 4.5.1/1.1.4')
    return dict(minimap2_version=version, minimap2_binary_sha256=binary_sha,
                R_version=r_version, dplyr_version=dplyr)

