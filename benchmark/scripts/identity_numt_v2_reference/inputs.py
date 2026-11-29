"""Check frozen input identities and stage search targets without changing the benchmark."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import random
import sys

ROOT=Path("benchmark/reports")
CONS=ROOT/"identity_numt_v2_construction_01"
SELECT=ROOT/"identity_numt_v2_targeted_source_selection_01"
G1=ROOT/"identity_numt_v2_g1_lean_final_01"
OLD=ROOT/"identity_numt_v2_source_feasibility_01"
MT=Path("assets/reference/NC_012920.1.fasta")
NUC=Path("assets/reference/grch38/GRCh38.p14.primary_assembly.nuclear_only.fasta")
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"identity_numt_v2"))
from verify import extract_intervals


def digest(path):
    with path.open("rb") as f:
        return sha256_stream(f)


def sha256_stream(f):
    h=sha256()
    for b in iter(lambda:f.read(4*1024*1024),b""):
        h.update(b)
    return h.hexdigest()


def seqhash(s):
    return sha256(s.encode()).hexdigest()


def rc(s):
    return s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]


def fasta(text):
    records={}
    for r in text.split(">")[1:]:
        name=r.split()[0]
        assert name not in records
        records[name]="".join(r.splitlines()[1:]).upper()
    return records


def dump(path, data):
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2)+"\n")


def read_jsonl(p):
    return [json.loads(l) for l in p.read_text().splitlines() if l]


def write_fasta(path, data):
    with path.open("w") as f:
        for name,seq in data.items():
            f.write(f">{name}\n{seq}\n")


def controls(out):
    rng=random.Random(456101)
    def dna(n):
        return "".join(rng.choice("ACGT") for _ in range(n))
    def change(s,sites):
        s=list(s)
        for j in sites:
            s[j]="ACGT"[("ACGT".index(s[j])+1)%4]
        return "".join(s)
    qs, refs, expected={},{},{}
    def add(name,seq,target,core, copies=1):
        qs[name]=seq
        expected[name]=dict(target_names=[f"C_{name}_{i+1}" for i in range(copies)],one_path=core)
        for ident in expected[name]["target_names"]:
            refs[ident]=dna(110)+target+dna(110)
    s=dna(100)
    add("partiel",dna(130)+s+dna(70),s,dict(P=100,M=100,L=300,S32=200))
    s=dna(100)
    add("groupe80",s,change(s,list(range(10,20))+list(range(62,72))),dict(P=100,M=80,L=100,S32=0))
    s=dna(100)
    add("periodique80",s,change(s,range(4,100,5)),dict(P=100,M=80,L=100,S32=0))
    s=dna(100); t=change(s,range(2,97,5))
    add("indel_bas",s,t[:51]+"A"+t[51:],dict(P=100,M=81,L=100,S32=-4))
    s=dna(117)
    t=change(s,[3,15,32,40,71,75,91,101])
    add("ambiguite",s[:60]+"N"+s[61:],t,dict(P=116,M=108,L=117))
    s=dna(152)
    add("repetitions",rc(s),s,dict(P=152,M=152,L=152),copies=3)
    write_fasta(out/"control_queries.fasta",qs)
    write_fasta(out/"control_subjects.fasta",refs)
    dump(out/"controls.json",expected)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--queries-only",action="store_true")
    args=p.parse_args(); out=args.work
    out.mkdir(parents=True,exist_ok=True)
    roots=json.loads((CONS/"provenance.json").read_text())["data_sha256"]
    hashes={}
    paths=[MT,NUC,*[CONS/x for x in ("manifest.jsonl","recipes.jsonl","raw.fastq","retained_expected.fasta","provenance.json","fixtures.jsonl")],
           *CONS.glob("*.xlsx"),*CONS.glob("*.md"),*SELECT.iterdir(),*G1.iterdir(),
           OLD/"public_hg38_NUMTs_nu2mtgeno.maf.gz"]
    for path in sorted(paths):
        hashes[str(path)]=digest(path)
        if str(path) in roots:
            assert hashes[str(path)]==roots[str(path)],path
    found={}
    with NUC.open("rb") as f:
        for line in f:
            if line.startswith(b">"):
                name=line[1:].split()[0].decode()
                assert name not in found
                found[name]=0
            else:
                found[name]+=len(line.rstrip())
    assert len(found)==190 and sum(found.values())==3099441038 and "NC_012920.1" not in found
    m=read_jsonl(CONS/"manifest.jsonl"); recipe=read_jsonl(CONS/"recipes.jsonl")
    assert len(m)==len(recipe)==51 and len({r["id"] for r in m})==51
    raw=(CONS/"raw.fastq").read_text().splitlines()
    assert len(raw)==204
    raw_by_id={i[1:]:(seq,q) for i,seq,op,q in zip(*[iter(raw)]*4) if i.startswith("@") and op=="+"}
    s=fasta((CONS/"retained_expected.fasta").read_text())
    assert len(s)==50 and raw_by_id.keys()=={r["id"] for r in m}=={r["id"] for r in recipe}
    groups, mapping={},{}
    for r in m:
        key=r["id"]; raw_seq,q=raw_by_id[key]
        a,b=r["trim_start0"],r["trim_end0"]
        observed=s.get(key,"")
        assert r["construction_qa"]=="PASS"
        assert len(raw_seq)==len(q)==r["raw_length"] and seqhash(q)==r["qual_sha256"] and seqhash(raw_seq)==r["raw_sha256"]
        assert all(33<=ord(c)<=126 for c in q) and set(raw_seq)<=set("ACGTN")
        assert (a is None and b is None and not observed and key not in s) or (
            0<=a<b<=len(raw_seq) and observed==raw_seq[a:b])
        assert len(observed)==r["retained_length"] and seqhash(observed)==r["retained_sha256"]
        if len(observed)>=100:
            c=min(observed,rc(observed))
            ident=groups.setdefault(c,f"Q{len(groups)+1:03}")
            mapping[key]=[ident,"+" if observed==c else "-"]
    assert len(mapping)==47
    write_fasta(out/"queries.fasta",{i:s for s,i in groups.items()})
    dump(out/"query_map.json",mapping)
    dump(out/"source_checks.json",dict(sha256=hashes,reference_records=found,reads=len(m),
         nonempty=len(s),informative=len(mapping),queries=len(groups)))
    rs=fasta(MT.read_text())["NC_012920.1"]
    assert len(rs)==16569
    write_fasta(out/"mt_double.fasta",{"NC_012920.1_circular2":rs*2})
    controls(out)
    print("Entrées validées",len(m),len(groups),"queries uniques, 190 séquences nucléaires",flush=True)
    if args.queries_only:
        return
    # Windows from the entire public MAF plus the selected parental intervals.
    ranges=defaultdict(list)
    for line in gzip.decompress((OLD/"public_hg38_NUMTs_nu2mtgeno.maf.gz").read_bytes()).decode().splitlines():
        if not line.startswith("s "):continue
        _,acc,st,length,strand,n,_=line.split()
        if acc not in found:continue
        st,length,n=map(int,(st,length,n))
        assert n==found[acc]
        a=st if strand=="+" else n-st-length
        ranges[acc].append((max(0,a-140),min(n,a+length+140)))
    for r in recipe:
        for s in r["segments"]:
            acc,a,b=s["accession"],s["start0"],s["end0"]
            if acc in found:
                ranges[acc].append((max(0,a-140),min(found[acc],b+140)))
    intervals=[]
    for acc,a in sorted(ranges.items()):
        merged=[]
        for lo,hi in sorted(a):
            if merged and lo<=merged[-1][1]:
                merged[-1]=(merged[-1][0],max(hi,merged[-1][1]))
            else:
                merged.append((lo,hi))
        intervals.extend((acc,l,r) for l,r in merged)
    seqs=extract_intervals(set(intervals))
    w={f"W{i:04}":[*t] for i,t in enumerate(intervals,1)}
    write_fasta(out/"counter_library.fasta",{k:seqs[tuple(t)] for k,t in w.items()})
    dump(out/"counter_windows.json",w)
    print("Contre-recherche",len(w),"fenêtres,",sum(len(s) for s in seqs.values()),"pb",flush=True)


if __name__=="__main__":
    main()
