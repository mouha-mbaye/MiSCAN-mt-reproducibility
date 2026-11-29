#!/usr/bin/env python3
"""Target-scoped circular rCRS alignment; canonical PAF without duplicate bases."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import os
import shlex

OPTIONS=['-x','sr','-c','--cs=short','--secondary=yes','-N','20']
EXEC_PREFIX=shlex.split(os.environ.get('MTDNA_EXEC_PREFIX',''))

def fasta(path):
    records={}
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            key=line[1:].split()[0]
            if key in records: raise ValueError('Duplicate FASTA key')
            records[key]=''
        else: records[key]+=line.strip().upper()
    return records

def rotation_offset(targets,length):
    rows=list(csv.DictReader(open(targets),delimiter='\t'))
    row=next(r for r in rows if r['locus']=='DLOOP')
    start,end=int(row['start']),int(row['end'])
    if not 1<=end<start<=length: raise ValueError('Expected circular DLOOP interval')
    # Break in the middle of the non-target arc; independent of variants/reads.
    return (end+start)//2

def units(cs):
    tokens=re.findall(r':[0-9]+|=[A-Za-z]+|\*[A-Za-z][A-Za-z]|[+-][A-Za-z]+',cs)
    if ''.join(tokens)!=cs: raise ValueError('Unsupported native cs operation')
    for t in tokens:
        if t[0]==':':
            for _ in range(int(t[1:])): yield '=',None
        elif t[0]=='=':
            for _ in t[1:]: yield '=',None
        elif t[0]=='*': yield 'X',t[1:].lower()
        else:
            for b in t[1:]: yield ('I' if t[0]=='+' else 'D'),b.lower()

def encode(ops):
    cigar=[]; cs=[]; matches=0; mismatches=0
    for op,value in ops:
        cg='M' if op in ('=','X') else op
        if cigar and cigar[-1][1]==cg: cigar[-1][0]+=1
        else: cigar.append([1,cg])
        if op=='=':
            matches+=1
            if cs and cs[-1][0]==':': cs[-1][1]+=1
            else: cs.append([':',1])
        elif op=='X': cs.append(['*',value]); mismatches+=1
        else:
            typ='+' if op=='I' else '-'; mismatches+=1
            if cs and cs[-1][0]==typ: cs[-1][1]+=value
            else: cs.append([typ,value])
    return ''.join(str(n)+op for n,op in cigar),''.join(t+str(v) for t,v in cs),matches,mismatches

def normalize(line,offset,length,reference_name,parent):
    f=line.rstrip().split('\t'); tags={t.split(':',2)[0]:t.split(':',2)[2] for t in f[12:]}
    ops=list(units(tags['cs'])); r=int(f[7]); q=0; pieces=[]; current=[]; start=r
    for op,value in ops:
        # An insertion at the seam belongs to the following piece, anchored by
        # the existing caller to the preceding circular reference base.
        if current and (r+offset)%length==0 and any(o!='I' for o,v in current):
            pieces.append((start,r,current)); current=[]; start=r
        current.append((op,value))
        if op!='I': r+=1
    if current: pieces.append((start,r,current))
    if r!=int(f[8]) or sum(op!='D' for op,v in ops)!=int(f[3])-int(f[2]):
        raise ValueError('Native cs/span mismatch')
    if int(f[8])-int(f[7])>length: raise ValueError('More than one circular traversal')
    out=[]
    for index,(a,b,part) in enumerate(pieces):
        if b==a: raise ValueError('Reference-free normalization piece')
        cigar,cs,matches,nm=encode(part); nq=sum(op!='D' for op,v in part)
        qs=int(f[2])+q if f[4]=='+' else int(f[3])-q-nq
        qe=qs+nq; q+=nq
        rs=(a+offset)%length; re=rs+(b-a)
        assert 0<=rs<re<=length
        row=f[:12]; row[2:4]=[str(qs),str(qe)]; row[5:9]=[reference_name,str(length),str(rs),str(re)]
        row[9:11]=[str(matches),str(len(part))]
        # Native whole-hit evidence counted once; no new scoring penalties.
        keep=[t for t in f[12:] if t.split(':',1)[0] not in {'cg','cs','NM','AS','ms','cm','s1','s2','de','rl','nn'}]
        keep += [f'cg:Z:{cigar}',f'cs:Z:{cs}',f'NM:i:{nm}',
                 f'AS:i:{tags["AS"] if index==0 else 0}',f'os:i:{tags["AS"]}',
                 f'oc:Z:{parent}',f'op:i:{index+1}',f'on:i:{len(pieces)}',f'ro:i:{offset}']
        out.append('\t'.join(row+keep))
    assert sum(int(x.split('\t')[3])-int(x.split('\t')[2]) for x in out)==int(f[3])-int(f[2])
    return out

def align(reference,query,output,metadata,targets):
    output=Path(output); evidence=Path(str(output)+'.evidence')
    if output.exists() or evidence.exists(): raise ValueError('Output/evidence already exists; use a fresh destination')
    ref=fasta(reference)
    if len(ref)!=1: raise ValueError('Single mitochondrial reference required')
    name,seq=next(iter(ref.items())); length=len(seq); offset=rotation_offset(targets,length)
    queries=fasta(query); rows=list(csv.DictReader(open(metadata),delimiter='\t')); mapping={}
    for r in rows:
        if 'read_id' in r: key=r['read_id']
        elif 'synthetic_read_id' in r: key=r['synthetic_read_id']
        elif 'filename' in r:
            if not r['filename'].lower().endswith('.ab1'): raise ValueError('Expected explicit .ab1 filename metadata')
            key=r['filename'][:-4]
        else: raise ValueError('Explicit read_id or filename metadata required')
        if key in mapping: raise ValueError('Duplicate metadata key')
        mapping[key]=r['locus']
    groups={'linear':{},'dloop':{}}
    for key,sequence in queries.items():
        base=key.split('|',1)[0]
        if base not in mapping: raise ValueError('Query lacks explicit locus metadata')
        groups['dloop' if mapping[base]=='DLOOP' else 'linear'][key]=sequence
    output.parent.mkdir(parents=True,exist_ok=True); evidence.mkdir()
    rotated=evidence/'rotated.fasta'; rotated.write_text('>'+name+'\n'+seq[offset:]+seq[:offset]+'\n')
    result=[]
    for group,reads in groups.items():
        if not reads: continue
        qp=evidence/(group+'.fasta'); qp.write_text(''.join('>'+k+'\n'+v+'\n' for k,v in reads.items()))
        rp=reference if group=='linear' else rotated
        with (evidence/(group+'.paf')).open('w') as dst,(evidence/(group+'.log')).open('w') as log:
            subprocess.run(EXEC_PREFIX+['minimap2']+OPTIONS+[str(rp),str(qp)],stdout=dst,stderr=log,check=True)
        lines=(evidence/(group+'.paf')).read_text().splitlines()
        for i,line in enumerate(lines):
            result.extend([line] if group=='linear' else normalize(line,offset,length,name,str(i+1)))
    output.write_text('\n'.join(result)+ ('\n' if result else ''))
    inputs={'reference':reference,'query':query,'metadata':metadata,'targets':targets}
    lock={k:hashlib.sha256(Path(v).read_bytes()).hexdigest() for k,v in inputs.items()}
    (evidence/'representation.json').write_text(json.dumps(dict(offset=offset,length=length,
        strategy='single_copy_target_rotation',options=OPTIONS,input_sha256=lock,
        output_sha256=hashlib.sha256(output.read_bytes()).hexdigest()),sort_keys=True,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','query','output','metadata','targets'): p.add_argument(name)
    args=p.parse_args(); align(**vars(args))
