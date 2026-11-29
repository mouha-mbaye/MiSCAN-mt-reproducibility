#!/usr/bin/env python3
"""New-version mitochondrial-only observations; original evidence stays immutable."""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('scoring',ROOT/'benchmark/scripts/evaluate_synthetic_level_a.py')
e=importlib.util.module_from_spec(spec);spec.loader.exec_module(e)
OUT=ROOT/'benchmark/results/synthetic_performance_circular'

def primary_truth(a,trimmed,sequences):
    """Admission depends only on frozen input bases/qualities and Mott intervals."""
    keep=[]
    for t in a['call_truth']:
        key=t['synthetic_read_id']; m=a['qm'][key]; z=trimmed[key]
        i=(int(t['reference_position'])-int(m['reference_start']))%len(a['ref'])
        qualities=list(map(int,m['qualities'].split(',')))
        if m['strand']=='-': i=len(qualities)-1-i
        base=sequences[key][i]
        retained=z['trim_start']!='NA' and int(z['trim_start'])<=i+1<=int(z['trim_end'])
        usable=base in 'ACGT' and qualities[i]>=20 and retained
        if usable==(t['expected_callable']=='TRUE'): keep.append(t)
    assert len(keep)==701 and sum(t['expected_callable']=='TRUE' for t in keep)==640
    return keep

def main():
    os.chdir(ROOT); a=e.audit()
    if OUT.exists(): raise RuntimeError('Fresh circular evaluation destination required')
    before={p:e.sha(ROOT/p) for p in (list(e.LOCKS)+[e.FASTA,e.QUALITIES,
        'benchmark/config/heteroplasmy_screen_frozen_v3.yml','config/variant_calling.yml',
        'R/trimming.R','R/variant_calling.R','R/numt_screen.R'])}
    old=e.OUT/'native'
    for stage in ('prepare','mt','observe_mt'):
        for p,h in json.loads((old/(stage+'.complete.json')).read_text()).items(): assert e.sha(old/p)==h
    trimmed={r['read_id']:r for r in e.table(old/'trimmed.tsv')}
    primary=primary_truth(a,trimmed,e.fasta(ROOT/e.FASTA))
    # Membership is locked before invoking the corrected observation path.
    native=OUT/'native';native.mkdir(parents=True)
    (OUT/'.gitignore').write_text('/native/\n')
    e.write(native/'primary_membership.tsv',primary)
    for name in ('metrics.tsv','trimmed.tsv','trimmed.fasta'): shutil.copyfile(old/name,native/name)
    env={**os.environ,'MTDNA_EXEC_PREFIX':'apptainer exec '+str(ROOT/'mtdna-sanger.sif'),
         'PYTHONDONTWRITEBYTECODE':'1'}
    with (native/'alignment_execution.log').open('w') as log:
        subprocess.run(['bash','bin/run_alignment.sh',e.REFERENCE,str(native/'trimmed.fasta'),
            str(native/'mt.paf'),str(native/'metrics.tsv')],check=True,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
    with (native/'observation_execution.log').open('w') as log:
        subprocess.run(['apptainer','exec','mtdna-sanger.sif','Rscript',
            'benchmark/scripts/observe_synthetic_level_a.R','observe_mt',str(native)],
            check=True,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
    snv,diagnostic,_=e.aggregate(native,OUT,include_identity=False)
    assert snv[0]['expected_positive']==260
    original=e.audit
    e.audit=lambda:{**a,'call_truth':primary}
    try:
        with tempfile.TemporaryDirectory(prefix='primary_callability_') as tmp:
            _,qualified,_=e.aggregate(native,Path(tmp),include_identity=False)
    finally: e.audit=original
    e.write(OUT/'synthetic_primary_callability_performance.tsv',qualified)
    assert qualified[0]['n_positions']==701
    for p,h in before.items(): assert e.sha(ROOT/p)==h,p
    e.write(OUT/'protected_integrity.tsv',[dict(path=p,sha256_before=h,sha256_after=e.sha(ROOT/p)) for p,h in before.items()])
    paths=[p for p in OUT.rglob('*') if p.is_file()]
    e.write(OUT/'result_manifest.tsv',[dict(path=str(p.relative_to(ROOT)),sha256=e.sha(p),size_bytes=p.stat().st_size) for p in sorted(paths)])
    print(json.dumps(dict(snv=snv[0],diagnostic_callability=diagnostic[0],primary_callability=qualified[0],
        identity='PENDING_RESOURCE_DEPENDENT_EXECUTION'),indent=2))

if __name__=='__main__': main()
