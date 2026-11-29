"""Reconstruct candidate paths from BLAST, LAST and genomic parent coordinates."""
from collections import defaultdict
import gzip
from itertools import groupby
import re

import numpy as np
from inputs import CONS, OLD, SELECT, read_jsonl, fasta, rc, extract_intervals
from Bio.Align import PairwiseAligner

ACGT=set("ACGT")
CIRCLE=16569
def root(p):
    return p["q"],p["side"],p["acc"],p["q0"],p["t0"],p["strand"],p["qseq"],p["tseq"]


def gapped_rc(s):
    return rc(s)


def path(q, side, acc, q0, t0, strand, a,b, source):
    assert len(a)==len(b) and a
    return dict(q=q,side=side,acc=acc,q0=q0,t0=t0,strand=strand,qseq=a.upper(),tseq=b.upper(),methods=[source])


def from_blast(file,side, method):
    for line in file.open():
        if line.startswith("#") or not line.strip():
            continue
        q,acc,l,r,x,y,a,b,expect,score=line.rstrip().split("\t")
        l,r,x,y=map(int,(l,r,x,y))
        sg="+" if (x<=y)==(l<=r) else "-"
        assert abs(r-l)+1==len(a.replace("-","")) and abs(y-x)+1==len(b.replace("-",""))
        if l>r:
            a,b=map(gapped_rc,(a,b))
        if "|" in acc:
            acc=acc.split("|")[1]
        if acc.endswith("_circular2"):
            acc="NC_012920.1"
        yield path(q,side,acc,min(l,r)-1,min(x,y)-1,sg,a,b,method)


def from_last(file,windows=None):
    block=[]
    for line in file.open():
        if not line.startswith("s "):
            continue
        block.append(line.split()[1:])
        if len(block)<2:
            continue
        (acc,t,n,ts,tl,b),(q,s,k,qs,ql,a)=block
        block=[]
        t,n,tl,s,k,ql=map(int,(t,n,tl,s,k,ql))
        tq=t if ts=="+" else tl-t-n
        qq=s if qs=="+" else ql-s-k
        if qs=="-":
            a,b=gapped_rc(a),gapped_rc(b)
        if windows:
            acc0,lo,hi=windows[acc]
            tq+=lo
            acc=acc0
        yield path(q,"nuc",acc,qq,tq,"+" if qs==ts else "-",a,b,"LAST")


def score_metrics(a,b,L):
    m=x=amb=ki=kd=0
    s=0
    resolved=[]
    q=-1
    category=[]
    for u,v in zip(a,b):
        assert not (u==v=="-")
        q+=u!="-"
        if u=="-":kd+=1; category.append("D")
        elif v=="-":ki+=1; category.append("I")
        elif u in ACGT and v in ACGT:
            resolved.append(q)
            if u==v:m+=1; category.append("=")
            else:x+=1; category.append("X")
        else:amb+=1; category.append("A")
    p=m+x;t=p+amb+ki+kd;B=p+amb+ki
    I=m/t if t else None
    C=B/L if L else None
    cigar=[]
    for cat,g in groupby(category):
        n=len(list(g))
        cigar.append(f"{n}{cat}")
        if cat in ("I","D"):s-=min(12+2*n,32+n)
    s+=2*m-8*x-amb
    return dict(M=m,X=x,A=amb,K_i=ki,K_d=kd,P=p,T=t,I=I,B=B,C=C,L=L,S32=s,
                C1P=(L>=100 and p>=100 and 5*m>=4*t),C0=(L>=100 and B>=100 and 2*B>=L and 5*m>=4*t),
                cigar="".join(cigar)),resolved


def segment(p,i,j):
    a,b=p["qseq"],p["tseq"]
    new=dict(p)
    new["q0"]+=sum(c!="-" for c in a[:i])
    new["t0"]+=sum(c!="-" for c in (b[:i] if p["strand"]=="+" else b[j:]))
    if p["side"]=="mt":
        new["t0"]%=CIRCLE
    new.update(qseq=a[i:j],tseq=b[i:j])
    return new


def maxima(p, cutoff):
    # For local subpaths, endpoints at paired columns. Whole gap runs are charged
    # once and no endpoint can be internal to a run.
    a,b=p["qseq"],p["tseq"]
    syms=["D" if u=="-" else "I" if v=="-" else "A" if u not in ACGT or v not in ACGT else
          "=" if u==v else "X" for u,v in zip(a,b)]
    bounds=np.array([i for i,s in enumerate(syms) if s in "=X"])
    if bounds.size<cutoff:
        return []
    f=np.array([100*(5*(s=="=")-4)+100*(s in "=X") for s in syms])
    f=np.r_[0,np.cumsum(f)]
    if np.max(f-np.minimum.accumulate(f))<100*cutoff:
        return []
    prefixM=np.r_[0,np.cumsum([s=="=" for s in syms])]
    prefixP=np.r_[0,np.cumsum([s in "=X" for s in syms])]
    ends=bounds+1
    starts=bounds[:,None]
    valid = ((prefixP[ends]-prefixP[starts]>=cutoff) &
             (5*(prefixM[ends]-prefixM[starts])>=4*(ends-starts)))
    vals=[]
    for s,g in groupby(syms):
        n=len(list(g))
        vals += ([-min(12+2*n,32+n)]+[0]*(n-1) if s in "DI"
                 else [2 if s=="=" else -8 if s=="X" else -1]*n)
    pref=np.r_[0,np.cumsum(vals)]
    z=np.where(valid,pref[ends]-pref[starts],-2000000000)
    mx=z.max()
    if mx==-2000000000:
        return []
    i,j=np.where(z==mx)
    return [segment(p,int(bounds[x]),int(ends[y])) for x,y in zip(i,j)]


def target_interval(p):
    l=len(p["tseq"].replace("-",""))
    return p["acc"],p["t0"],p["t0"]+l


def verify(p,qt,sseq):
    a,b=p["qseq"],p["tseq"]
    aa,bb=a.replace("-",""),b.replace("-","")
    L=len(qt)
    assert qt[p["q0"]:p["q0"]+len(aa)]==aa,(p["q"],p["methods"],"query")
    assert bb==(sseq if p["strand"]=="+" else rc(sseq)),(p["q"],p["methods"],"subject")
    m,res=score_metrics(a,b,L)
    resolved={p["q0"]+i for i in res}
    assert m["B"]==len(aa) and m["B"]+p["q0"]<=L and m["P"]==len(resolved)
    return m,resolved


def pair_strings(aln):
    return str(aln[0]),str(aln[1])


def align_ref(q,acc,lo,hi,seq,target,strand,side,glocal=False):
    # Independent affine DP. Glocal fixes query ends and leaves target ends free.
    aligner=PairwiseAligner(mode="global" if glocal else "local",match_score=2,
                            mismatch_score=-1,open_gap_score=-4,extend_gap_score=-1)
    if glocal:
        aligner.query_end_gap_score=0
    rs=target if strand=="+" else rc(target)
    res=aligner.align(rs,seq)
    if not res.score>0:
        return
    for aln in res[:1] if isinstance(res,list) else __import__("itertools").islice(res,1):
        a,b=pair_strings(aln)
        co=aln.coordinates
        tl,tr=int(co[0,0]),int(co[0,-1]);ql=int(co[1,0])
        loc=lo+tl if strand=="+" else hi-tr
        pp=path(q,side,acc,ql,loc,strand,b,a,"DP_SEMIGLOBAL" if glocal else "DP_LOCAL")
        # Free target margins appear as terminal deletions in global traceback.
        first=next(i for i,x in enumerate(b) if x!="-")
        last=len(b)-next(i for i,x in enumerate(reversed(b)) if x!="-")
        yield segment(pp,first,last)


def normalize(p,qid,canonical_strand,L):
    v=dict(p)
    v["q"]=qid
    if canonical_strand=="-":
        v["q0"]=L-v["q0"]-len(v["qseq"].replace("-",""))
        v["strand"]="-" if v["strand"]=="+" else "+"
        v["qseq"],v["tseq"]=map(gapped_rc,(v["qseq"],v["tseq"]))
    if v["side"]=="mt":
        v["t0"]%=CIRCLE
    return v


def parents(recipes,manifest,qmap):
    intervals={(s["accession"],s["start0"],s["end0"]) for r in recipes if r["id"] in qmap for s in r["segments"]}
    refs=extract_intervals(intervals)
    for r in recipes:
        id=r["id"]
        if id not in qmap:continue
        m=manifest[id]
        qid,orientation=qmap[id]
        lo,hi=m["trim_start0"],m["trim_end0"]
        for s,c in zip(r["segments"],m["contributions"]):
            acc,x,y=s["accession"],s["start0"],s["end0"]
            ref=refs[acc,x,y]
            a=[];b=[];pos=0
            for e in sorted(s["events"],key=lambda e:e["pos0"]):
                dest=e["pos0"]-x
                a.append(ref[pos:dest]); b.append(ref[pos:dest])
                old,new=e["ref"],e["alt"]
                assert ref[dest:dest+len(old)]==old
                a.append(new+"-"*max(0,len(old)-len(new)))
                b.append(old+"-"*max(0,len(new)-len(old)))
                pos=dest+len(old)
            a.append(ref[pos:]);b.append(ref[pos:])
            a,b="".join(a),"".join(b)
            sg=s["strand"]
            if sg=="-":a,b=gapped_rc(a),gapped_rc(b)
            p=path(qid,"mt" if acc=="NC_012920.1" else "nuc",acc,c["read_start0"]-lo,x,sg,a,b,"PARENT_VERIFIE")
            keep=[]
            pos=c["read_start0"]
            for i,nt in enumerate(a):
                if nt!="-":
                    if lo<=pos<hi:keep.append(i)
                    pos+=1
            if keep:
                p=segment(p,min(keep),max(keep)+1)
                yield normalize(p,qid,orientation,m["retained_length"])


def maf_models(recipes, manifest, qmap, queries):
    import openpyxl
    f=SELECT/"IDENTITY_NUMT_V2_SELECTED_SOURCES.xlsx"
    w=openpyxl.load_workbook(f,read_only=True,data_only=True)
    header,*rows=w["Inventaire"].values
    index={r[0]:dict(zip(header,r)) for r in rows}
    w.close()
    lines=gzip.decompress((OLD/"public_hg38_NUMTs_nu2mtgeno.maf.gz").read_bytes()).decode().splitlines()
    for r in recipes:
        key=r["id"]
        if key not in qmap or len(r["segments"])!=1:
            continue
        s=r["segments"][0]
        sid=s["source"].split("_EXT")[0]
        if not sid.startswith("MAF_"):continue
        source=index[sid];pos=source["Start0"]
        if s["start0"]>pos or s["end0"]<source["End0"]:continue
        if any(len(e["ref"])!=len(e["alt"]) for e in s["events"]):continue
        m=manifest[key];qid,orient=qmap[key]
        l=pos-s["start0"]-m["trim_start0"]; h=l+source["Longueur"]
        if not (0<=l<h<=m["retained_length"]):continue
        aa=queries[qid] if orient=="+" else rc(queries[qid])
        aa=aa[l:h]
        a,b=map(int,re.search(r"colonnes (\d+):(\d+)",source["Preuve"]).groups())
        row=int(sid.split("_")[1]); mt=lines[row-1].split();nuc=lines[row].split()
        mt0=int(mt[2])+sum(c!="-" for c in mt[-1][:a])
        bseq=mt[-1][a:b].upper();nseq=nuc[-1][a:b].upper()
        minus=source["Brin_MAF"]=="-"
        modeled=iter(rc(aa) if minus else aa)
        new="".join("-" if nt=="-" else next(modeled) for nt in nseq)
        assert next(modeled,None) is None
        if minus:new,bseq=map(gapped_rc,(new,bseq))
        p=path(qid,"mt","NC_012920.1",l,mt0%CIRCLE,"-" if minus else "+",new,bseq,"MAF_PROJETE")
        yield normalize(p,qid,orient,m["retained_length"])
