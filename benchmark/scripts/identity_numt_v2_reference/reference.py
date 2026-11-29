"""Collect independently verified paths and adjudicate a read-level reference."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from fractions import Fraction as F
from itertools import combinations, islice
import json
from multiprocessing import get_context
import os
from pathlib import Path

import Bio
from Bio.Align import PairwiseAligner, substitution_matrices

from inputs import CONS, MT, fasta, read_jsonl, rc, extract_intervals
from paths import (CIRCLE, from_blast, from_last, maf_models, maxima, parents, path, root,
                   score_metrics, segment, target_interval, verify)

NEGATIVE={"NEGATIVE_CERTIFIED_IN_DOMAIN","NEGATIVE_METHOD_BOUNDED"}
DNA=set("ACGT")
CLASSES=["too_short_to_interpret","complex_alignment","unmapped_both","mt_only_detected",
         "nuclear_only_detected","competitive_mt_nuclear","mitochondrial_preferred",
         "nuclear_preferred","uncertain"]
worker_mt=None


def exact_compare(a,b):
    diff = [F(a["M"],a["T"])-F(b["M"],b["T"]), F(a["B"],a["L"])-F(b["B"],b["L"]),
            a["B"]-b["B"],a["S32"]-b["S32"]]
    i,c,l,s=diff
    if abs(i)<=F(1,100) and abs(c)<=F(1,10) and abs(l)<=50 and abs(s)<=50:
        return "competitive_mt_nuclear"
    def better(i,c,l,s):
        return (i>=F(2,100) and c>=-F(1,10)) or (
            i>=-F(1,100) and (c>=F(2,10) or l>=100 or s>=100))
    left,right=better(*diff),better(*[-x for x in diff])
    return ("mitochondrial_preferred" if left else "nuclear_preferred") if left!=right else "uncertain"


def dp_aligners():
    for cost in (-3,-2):
        alphabet="ACGTN"
        matrix=substitution_matrices.Array(alphabet=alphabet,dims=2)
        for a in alphabet:
            for b in alphabet:
                matrix[a,b]=2 if a==b and a!="N" else cost
        al=PairwiseAligner(mode="local",substitution_matrix=matrix,gap_score=cost)
        yield f"LINEAR_{cost}",al,(8+cost)*50/5,False
    al=PairwiseAligner(mode="local",match_score=2,mismatch_score=-1,
                       open_gap_score=-7,extend_gap_score=-3)
    yield "AFFINE",al,0,False
    semi=PairwiseAligner(mode="global",match_score=2,mismatch_score=-1,
                         open_gap_score=-7,extend_gap_score=-3)
    semi.end_deletion_score=0
    yield "SEMIGLOBAL_AFFINE",semi,0,True


def tile_scan(args):
    q,query=args
    genome=worker_mt
    # Candidate spans with I>=0.8 consume at most floor(1.25L) target bases.
    width=256
    maximum=5*len(query)//4
    result=[]
    cap=0
    for name,al,threshold,semiglobal in dp_aligners():
        if semiglobal and len(query)>200:
            continue
        for i in range(0,len(genome),width):
            hi=min(i+width,len(genome))+maximum
            forward=(genome*2)[i:hi]
            for sg,t in [("+",forward),("-",rc(forward))]:
                score=al.score(t,query)
                if score<threshold:
                    continue
                paths=al.align(t,query)
                seen=0
                for aln in islice(paths,9):
                    seen+=1
                    if seen==9:
                        cap+=1
                        break
                    t0,t1=map(int,aln.coordinates[0,[0,-1]])
                    q0=int(aln.coordinates[1,0])
                    v=path(q,"mt","NC_012920.1",q0,(i+t0 if sg=="+" else hi-t1)%CIRCLE,
                           sg,str(aln[1]),str(aln[0]),f"DP_TILE_{name}")
                    if semiglobal:
                        a=v["qseq"]
                        v=segment(v,len(a)-len(a.lstrip("-")),len(a.rstrip("-")))
                    result.append(v)
    return q,result,cap


def absorb(p, q, seen):
    if p["side"]=="mt":
        p["t0"]%=CIRCLE
        if len(p["tseq"].replace("-",""))>CIRCLE:
            return
    m,_=score_metrics(p["qseq"],p["tseq"],len(q[p["q"]]))
    # All candidate supports and structural anchors must be qualified after recounting.
    if m["P"]<50:
        return
    candidates = [p] if 5*m["M"]>=4*m["T"] else []
    candidates += maxima(p,100)
    # A path with many unqualified columns may still contain a sound anchoring segment.
    if not candidates or not any(score_metrics(z["qseq"],z["tseq"],len(q[z["q"]]))[0]["C1P"] for z in candidates):
        candidates += maxima(p,50)
    for v in candidates:
        k=root(v)
        if k in seen:
            seen[k]["methods"]=sorted(set(seen[k]["methods"])|set(v["methods"]))
        else:
            seen[k]=dict(v)


def controls(work):
    q=fasta((work/"control_queries.fasta").read_text())
    r=fasta((work/"control_subjects.fasta").read_text())
    controls=json.loads((work/"controls.json").read_text())
    results={k:defaultdict(set) for k in ("BLAST_RAW","BLAST_CLIP","LAST_RAW","LAST_CLIP","DP_LOCAL")}
    for method,paths in [("BLAST",from_blast(work/"controls_blast.out","nuc","CTL")),
                         ("LAST",from_last(work/"controls_last.out"))]:
        for v in paths:
            acc=v["acc"]
            if acc not in controls[v["q"]]["target_names"]:
                continue
            for model,rows in [("RAW",[v]),("CLIP",maxima(v,100))]:
                for p in rows:
                    acc,a,b=target_interval(p)
                    m,_=verify(p,q[p["q"]],r[acc][a:b])
                    if m["C1P"]:
                        results[f"{method}_{model}"][p["q"]].add(acc)
    for ident,c in controls.items():
        que=q[ident]
        paths=[]
        for name,seq in r.items():
            for sg,t in [("+",seq),("-",rc(seq))]:
                for profile,al,threshold,semiglobal in dp_aligners():
                    if semiglobal and len(que)>200:
                        continue
                    alns=al.align(t,que)
                    for a in islice(alns,8):
                        t0,t1=map(int,a.coordinates[0,[0,-1]])
                        q0=int(a.coordinates[1,0])
                        v=path(ident,"nuc",name,q0,t0 if sg=="+" else len(t)-t1,sg,
                               str(a[1]),str(a[0]),f"CONTROL_DP_{profile}")
                        if semiglobal:
                            seq=v["qseq"]
                            v=segment(v,len(seq)-len(seq.lstrip("-")),len(seq.rstrip("-")))
                        paths.extend([v,*maxima(v,100)])
        for p in paths:
            if p["acc"] not in c["target_names"]:
                continue
            acc,a,b=target_interval(p)
            m,_=verify(p,que,r[acc][a:b])
            if m["C1P"]:
                results["DP_LOCAL"][ident].add(acc)
    # Retain explicit counts on the same expected loci. Off-target hits do not count as recovery.
    return [{"id":name,**c,**{k:sorted(v[name]) for k,v in results.items()}} for name,c in controls.items()]


def overlaps(a,b):
    return max(0,min(a["qend"],b["qend"])-max(a["q0"],b["q0"]))


def split_structure(candidates,L):
    # Clusters of identical query anchors are interchangeable for the exclusivity
    # calculation. Retain a verified representative per side, locus and anchor set.
    ordered=sorted(candidates,key=lambda p:(-p["P"],-p["S32"],p["id"]))
    reps={}
    for p in ordered:
        key=(p["side"],p["q0"],p["qend"],tuple(p["resolved"]))
        reps.setdefault(key,p)
    paths=list(reps.values())
    mask={p["id"]:sum(1<<j for j in p["resolved"]) for p in paths}
    all_anchors=0
    for x in mask.values():
        all_anchors |= x
    single=next((p for p in ordered if p["q0"]==0 and p["qend"]==L and
                 L-p["P"]<=max(3,p["A"]) and p["C1P"]),None)
    if single:
        simple_mask=sum(1<<j for j in single["resolved"])
        # A verified end-to-end parent or recovered local path can explain
        # mismatches, ambiguities and ordinary short insertions. Alternative
        # anchors that happen to pair an inserted base do not require a split.
        if simple_mask & all_anchors == all_anchors or (
            "PARENT_VERIFIE" in single["methods"] and single["K_i"]<=3 and single["K_d"]<=3
        ):
            return "SIMPLE_ETAYEE",[single["id"]],[]
    superset_masks=list(set(mask.values()))
    for a,b in combinations(paths,2):
        if overlaps(a,b)>10:
            continue
        x,y=mask[a["id"]],mask[b["id"]]
        u,v=(x&~y).bit_count(),(y&~x).bit_count()
        if min(u,v)<50:
            continue
        together=x|y
        explanatory=any(z&together==together for z in superset_masks)
        if not explanatory:
            return "SPLIT_TEMOIN_NECESSITE_INDETERMINEE",[a["id"],b["id"]],[u,v]
    # A collinear path resolving essentially the query is a sufficient simple
    # explanation on the verified anchors. Unresolved ACGT insertions limited to
    # recorded columns do not by themselves create another >=50-nt anchor.
    if single:
        return "SIMPLE_ETAYEE",[single["id"]],[]
    if ordered and L<100:
        return "NON_REQUISE_LONGUEUR",[],[]
    return "STRUCTURE_INDETERMINEE",[],[]


def decisions(record,q,paths,bounds,dpstate,control_rows, nuclear_done):
    L=record["retained_length"]
    if L<100:
        return dict(structure="NON_REQUISE_LONGUEUR",status="ADJUDICATED",
                    label="too_short_to_interpret",admissible=[],mt="NOT_SEARCHED_BY_LENGTH",
                    nuc="NOT_SEARCHED_BY_LENGTH",reason="Priorité de longueur et entrée vérifiée.",
                    mt_best=[],nuc_best=[],structure_paths=[],exclusive=[])
    states={}
    best={}
    why={}
    dp_valid=all(set(c["target_names"])<=set(c["DP_LOCAL"]) for c in control_rows)
    for side in ("mt","nuc"):
        p=[p for p in paths if p["side"]==side and p["C1P"]]
        best[side]=[v for v in p if v["S32"]==max(x["S32"] for x in p)] if p else []
        if p:
            states[side]="QUALIFIED_SUPPORT";why[side]="Chemin vérifié C1-P."
        elif sum(c in DNA for c in q)<100:
            states[side]="NEGATIVE_CERTIFIED_IN_DOMAIN";why[side]="Moins de 100 bases ACGT disponibles côté query."
        elif side=="mt" and any(max(int(x["max_plus"]),int(x["max_minus"]))<int(x["minimum_qualified"]) for x in bounds):
            states[side]="NEGATIVE_CERTIFIED_IN_DOMAIN";why[side]="Borne DP stricte sous le minimum de tout chemin C1-P sur rCRS circulaire."
        elif side=="mt" and dpstate.get("certified_by_tiles"):
            states[side]="NEGATIVE_CERTIFIED_IN_DOMAIN"
            why[side]="Couverture des deux brins par tuiles, bornes et DP à P saturé à 100 dans chaque tuile résiduelle."
        elif side=="mt" and dp_valid and dpstate["completed"] and not dpstate["capped"]:
            states[side]="NEGATIVE_METHOD_BOUNDED";why[side]="BLAST et DP locale tuilée rCRS achevés; contrôles ciblés récupérés par DP."
        else:
            states[side]="UNKNOWN_SEARCH"
            why[side]="Pas de candidat C1-P. Limite de découverte pleine référence, cap ou caractérisation insuffisante."
    if sum(c in DNA for c in q)<100:
        struct,ev,exclusive="SIMPLE_PAR_IMPOSSIBILITE_DEUX_ANCRAGES",[],[]
    else:
        struct,ev,exclusive=split_structure(paths,L)
    simple=struct.startswith("SIMPLE")
    classes=set()
    a,b=states["mt"],states["nuc"]
    if a==b=="QUALIFIED_SUPPORT":
        classes={exact_compare(x,y) for x in best["mt"] for y in best["nuc"]}
    elif a=="QUALIFIED_SUPPORT" and b in NEGATIVE:classes={"mt_only_detected"}
    elif b=="QUALIFIED_SUPPORT" and a in NEGATIVE:classes={"nuclear_only_detected"}
    elif a in NEGATIVE and b in NEGATIVE:classes={"unmapped_both"}
    if simple and not classes and "UNKNOWN_SEARCH" in (a,b) and "QUALIFIED_SUPPORT" in (a,b):
        side = "mt" if a=="QUALIFIED_SUPPORT" else "nuc"
        classes = {f"{'mt' if side=='mt' else 'nuclear'}_only_detected",
                   "competitive_mt_nuclear","mitochondrial_preferred","nuclear_preferred","uncertain"}
        if all(p["I"]==1 and p["C"]==1 and p["P"]==L and p["S32"]==2*L for p in best[side]):
            classes.remove("nuclear_preferred" if side=="mt" else "mitochondrial_preferred")
    if not simple and classes:
        classes.add("complex_alignment")
    if struct=="NECESSITE_COMPLEXE_ETABLIE":
        label="complex_alignment";status="ADJUDICATED";admissible=[]
    elif simple and len(classes)==1:
        label=next(iter(classes));status="ADJUDICATED";admissible=[]
    elif classes and 1<len(classes)<=5:
        label=None;status="PARTIALLY_ADJUDICABLE";admissible=sorted(classes,key=CLASSES.index)
    else:
        label=None;status="NON_ADJUDICABLE";admissible=[]
    reason=f"mt: {why['mt']} nuc: {why['nuc']} Structure: {struct}."
    return dict(structure=struct,status=status,label=label,admissible=admissible,
                mt=a,nuc=b,reason=reason,mt_best=[p["id"] for p in best["mt"]],
                nuc_best=[p["id"] for p in best["nuc"]],structure_paths=ev,exclusive=exclusive)


def exact_followup(work,queries):
    if not (work/"mt_exact.tsv").exists():
        return {}
    def read(p):
        with p.open() as f:
            return list(csv.DictReader(f,delimiter="\t"))
    tiled=defaultdict(list)
    for row in read(work/"mt_followup.tsv"):
        tiled[row["query"]].append({k:int(v) for k,v in row.items() if k!="query"})
    exact_rows={}
    for row in read(work/"mt_exact.tsv"):
        key=tuple(row[k] for k in ("query","strand_index","start0"))
        assert key not in exact_rows
        exact_rows[key]=row
    result={}
    for q,tiles in tiled.items():
        keys={(s,i) for s in (0,1) for i in range(0,CIRCLE,128)}
        assert len(tiles)==len(keys) and {(v["strand_index"],v["start0"]) for v in tiles}==keys
        uncertain=0
        for row in tiles:
            assert row["end0"]==min(row["start0"]+128,CIRCLE)+5*len(queries[q])//4
            if row["a"]:
                assert row["max_score"]<100*row["a"]
                continue
            key=(q,str(row["strand_index"]),str(row["start0"]))
            e=exact_rows.pop(key)
            assert int(e["end0"])==row["end0"]
            row["exact_max"]=int(e["max_5M_minus_4T_P100"])
            uncertain+=row["exact_max"]>=0
        result[q]=dict(tiles=tiles,certified=uncertain==0,positive_tiles=uncertain)
    assert not exact_rows
    return result


def label_and_export(w,out,manifest,queries,qmap,query_paths,b,dpstate,ctrls,counts,complete):
    followup=exact_followup(w,queries)
    for q,proof in followup.items():
        # Follow-up negatives must not contradict a verified positive path.
        if proof["certified"]:
            assert not any(p["side"]=="mt" and p["C1P"] for p in query_paths[q])
        dpstate[q]["certified_by_tiles"]=proof["certified"]
    reference=[]
    for id,m in manifest.items():
        qid,orientation=qmap.get(id,(None,None))
        d=decisions(m,queries.get(qid,""),query_paths.get(qid,[]),b.get(qid,[]),
                    dpstate.get(qid,{}),ctrls,complete["nuc_blast"])
        reference.append(dict(id=id,panel=m["panel"],lot=m["lot"],block=m["group"],
                              origin=m["origin"],L=m["retained_length"],query=qid,
                              canonical_orientation=orientation,pairs=m["pair_ids"],**d))
    print(Counter((r["panel"],r["lot"],r["status"]) for r in reference),flush=True)
    from export_reference import export
    export(w,out,reference,query_paths,ctrls,b,dpstate,counts,complete,followup)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work",type=Path)
    cli.add_argument("out",type=Path)
    cli.add_argument("--reuse-verified-paths",action="store_true")
    args=cli.parse_args();w=args.work;out=args.out
    manifest={m["id"]:m for m in read_jsonl(CONS/"manifest.jsonl")}
    recipes=read_jsonl(CONS/"recipes.jsonl")
    queries=fasta((w/"queries.fasta").read_text())
    qmap=json.loads((w/"query_map.json").read_text())
    windows=json.loads((w/"counter_windows.json").read_text())
    mt=fasta(MT.read_text())["NC_012920.1"]
    complete={}
    for name in ("mt_blast","nuc_blast","nuc_counter","controls_blast","controls_last"):
        complete[name]=(w/f"{name}.done").read_text().strip()=="exit=0"
        assert complete[name]
    for name in ("mt_blast","nuc_blast"):
        text=(w/f"{name}.out").read_text()
        assert {l.split()[-1] for l in text.splitlines() if l.startswith("# Query: ")}==set(queries)
        assert f"# BLAST processed {len(queries)} queries" in text
    ctrls=controls(w)
    print("Contrôles",[(c["id"],len(c["BLAST_CLIP"]),len(c["LAST_CLIP"]),len(c["DP_LOCAL"])) for c in ctrls],flush=True)
    if args.reuse_verified_paths:
        previous=json.loads((out/"search_evidence.json").read_text())
        query_paths=defaultdict(list)
        with gzip.open(out/"verified_paths.jsonl.gz","rt") as source:
            for line in source:
                p=json.loads(line)
                query_paths[p["q"]].append(p)
        assert sum(map(len,query_paths.values()))==previous["total_path_records"]
        label_and_export(w,out,manifest,queries,qmap,query_paths,previous["mt_certificate"],
                         previous["DP_tiled"],ctrls,previous["counts"],complete)
        return
    seen={}
    stream=[
        ("parents",parents(recipes,manifest,qmap)),
        ("MAF projeté",maf_models(recipes,manifest,qmap,queries)),
        ("BLAST mt",from_blast(w/"mt_blast.out","mt","BLAST_MT")),
        ("BLAST nuc",from_blast(w/"nuc_blast.out","nuc","BLAST_GRCH38")),
        ("LAST nuc",from_last(w/"nuc_counter.out",windows)),
    ]
    counts={}
    for name,rows in stream:
        c=0
        for p in rows:
            c+=1
            absorb(p,queries,seen)
        counts[name]=c
        print(name,c,"candidats qualifiés cumulatifs",len(seen),flush=True)
    b=defaultdict(list)
    with (w/"mt_bound.tsv").open() as f:
        for v in csv.DictReader(f,delimiter="\t"):
            b[v["query"]].append({k:int(x) for k,x in v.items() if k!="query"})
    assert set(b)==set(queries)
    global worker_mt
    worker_mt=mt
    dpstate={}
    # Run independent tiled mt counter-search where it can change adjudication.
    todo=[(k,q) for k,q in queries.items() if sum(c in DNA for c in q)>=100 and
          not any(max(v["max_plus"],v["max_minus"])<v["minimum_qualified"] for v in b[k])]
    for q in queries:
        dpstate[q]=dict(completed=False,capped=False,multiplicity_tiles=0)
    with get_context("fork").Pool(min(6,len(os.sched_getaffinity(0)))) as pool:
        for q,rows,cap in pool.imap(tile_scan,todo):
            dpstate[q]=dict(completed=True,capped=bool(cap),multiplicity_tiles=cap)
            for p in rows:
                absorb(p,queries,seen)
    print("Tuiles DP",len(todo),"chemins qualifiés uniques",len(seen),flush=True)
    nuc=extract_intervals({target_interval(p) for p in seen.values() if p["side"]=="nuc"})
    query_paths=defaultdict(list)
    for j,(_,p) in enumerate(sorted(seen.items()),1):
        k,a,z=target_interval(p)
        ref=(mt*2)[a:z] if p["side"]=="mt" else nuc[k,a,z]
        m,res=verify(p,queries[p["q"]],ref)
        assert m["P"]>=50 and 5*m["M"]>=4*m["T"]
        pp={**p,**m,"resolved":sorted(res),"id":f"P{j:06}",
            "qend":p["q0"]+m["B"],"tend_unrolled":z}
        query_paths[p["q"]].append(pp)
    label_and_export(w,out,manifest,queries,qmap,query_paths,b,dpstate,ctrls,counts,complete)


if __name__=="__main__":
    main()
