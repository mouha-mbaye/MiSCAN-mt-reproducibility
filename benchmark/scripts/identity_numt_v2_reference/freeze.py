"""Check and seal the reference package, before official predictions."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
from fractions import Fraction as F
import gzip
import io
import json
from pathlib import Path
import subprocess

from openpyxl import load_workbook

from inputs import CONS, MT, NUC, digest, dump, fasta, rc, read_jsonl
from paths import score_metrics
from reference import CLASSES, exact_compare

STATUS="REFERENCE_FROZEN_READY_FOR_G3"
PREFIX="IDENTITY_NUMT_V2_REFERENCE"
ARTIFACTS=("reference.jsonl","verified_paths.jsonl.gz","search_evidence.json",
           "ANALYSIS_PLAN.md",f"{PREFIX}_01_REPORT.md",f"{PREFIX}_LABELS.xlsx",
           f"{PREFIX}_EVIDENCE.xlsx")


def sentinels():
    for L,M,X,A,D,expected in [
        (99,99,0,0,0,False),(100,99,0,1,0,False),
        (100,80,20,0,0,True),(100,79,21,0,0,False),
        (100,81,19,0,1,True),(150,90,20,0,0,True),
    ]:
        a="A"*(M+X)+"N"*A+"-"*D
        b="A"*M+"C"*X+"N"*A+"G"*D
        m,_=score_metrics(a,b,L)
        assert m["C1P"]==expected
        assert m["S32"]==2*M-8*X-A-(min(12+2*D,32+D) if D else 0)
    # Change one coordinate at a time to check inclusive decision margins.
    a=dict(M=180,T=200,B=200,L=500,S32=200)
    for k,v,class_name in [
        ("S32",150,"competitive_mt_nuclear"),("S32",149,"uncertain"),
        ("S32",100,"mitochondrial_preferred"),("S32",300,"nuclear_preferred"),
        ("B",150,"competitive_mt_nuclear"),("B",149,"uncertain"),
        ("B",100,"mitochondrial_preferred"),("M",178,"competitive_mt_nuclear"),
        ("M",177,"uncertain"),("M",176,"mitochondrial_preferred"),
    ]:
        assert exact_compare(a,{**a,k:v})==class_name


def check_exact(work):
    """Exercise the exact recurrence and traceback on known loci and 99-nt negatives."""
    refs=fasta((work/"control_subjects.fasta").read_text())
    target=work/"exact_control_target.fasta"
    tiles=work/"exact_control_tiles.tsv"
    result={}
    for name in ("groupe80","periodique80","indel_bas","ambiguite"):
        ref=refs[f"C_{name}_1"]
        target.write_text(f">NC_012920.1_circular2\n{ref}\n")
        tiles.write_text(f"query strand lo hi a v th\n{name} 0 0 {len(ref)} 0 0 0\n{name} 0 110 209 0 0 0\n")
        completed=subprocess.run([work/"mt_exact",work/"control_queries.fasta",target,tiles],
                                 text=True,capture_output=True,check=True)
        positive,negative=csv.DictReader(io.StringIO(completed.stdout),delimiter="\t")
        a,b=positive["qseq"],positive["tseq"]
        m,_=score_metrics(a,b,len(a.replace("-","")))
        score=5*m["M"]-4*m["T"]
        assert m["C1P"] and score==int(positive["max_5M_minus_4T_P100"])
        assert int(negative["max_5M_minus_4T_P100"])<0
        result[name]=dict(P=m["P"],objective=score,truncated_has_no_path=True)
    return result


def check_package(out,e):
    source={r["id"]:r for r in read_jsonl(CONS/"manifest.jsonl")}
    retained=fasta((CONS/"retained_expected.fasta").read_text())
    ref=read_jsonl(out/"reference.jsonl")
    assert len(ref)==len(source)==51 and {r["id"] for r in ref}==source.keys()
    query={}
    for r in ref:
        m=source[r["id"]]
        assert (r["panel"],r["lot"],r["block"],r["origin"],r["L"])==(
            m["panel"],m["lot"],m["group"],m["origin"],m["retained_length"])
        assert (r["label"] in CLASSES)==(r["status"]=="ADJUDICATED")
        assert set(r["admissible"])<=set(CLASSES)
        assert (len(r["admissible"])>=2)==(r["status"]=="PARTIALLY_ADJUDICABLE")
        if r["L"]<100:
            assert r["label"]=="too_short_to_interpret" and r["query"] is None
        else:
            s=retained[r["id"]]
            canonical=s if r["canonical_orientation"]=="+" else rc(s)
            assert canonical==min(s,rc(s))
            assert query.setdefault(r["query"],canonical)==canonical
    assert len(query)==44
    paths={}
    with gzip.open(out/"verified_paths.jsonl.gz","rt") as f:
        for line in f:
            p=json.loads(line)
            assert p["id"] not in paths
            assert len(p["qseq"])==len(p["tseq"])
            assert p["qseq"].replace("-","")==query[p["q"]][p["q0"]:p["qend"]]
            m,pos=score_metrics(p["qseq"],p["tseq"],len(query[p["q"]]))
            assert all(p[k]==v for k,v in m.items()) and p["P"]>=50 and 5*p["M"]>=4*p["T"]
            assert p["resolved"]==[p["q0"]+j for j in pos]
            paths[p["id"]]=p
    assert len(paths)==e["total_path_records"]
    for r in ref:
        for side in ("mt","nuc"):
            hs=r[f"{side}_best"]
            assert bool(hs)==(r[side]=="QUALIFIED_SUPPORT")
            assert all(paths[h]["C1P"] and paths[h]["q"]==r["query"] and paths[h]["side"]==side for h in hs)
        assert all(paths[h]["q"]==r["query"] for h in r["structure_paths"])
    core=[r for r in ref if (r["panel"],r["lot"])==("COEUR","TEST")]
    assert len(core)==20 and len({r["block"] for r in core})==12
    assert all(r["status"]=="ADJUDICATED" and r["structure"]=="SIMPLE_ETAYEE" for r in core)
    proof={x["id"]:x for x in e["core_preference_proofs"]}
    for r in core:
        if r["label"]=="nuclear_preferred":
            b=proof[r["id"]]
            assert b["invariant_nuclear_preference"] and b["query"]==r["query"]
            assert max(b["max_plus"],b["max_minus"])<100*b["a"]
            assert F(b["nuclear_min_I"])-F(b["b"],100)>=F(2,100) and F(b["nuclear_min_C"])>=F(9,10)
        else:
            assert r["label"]=="nuclear_only_detected" and r["mt"]=="NEGATIVE_CERTIFIED_IN_DOMAIN"
            q=r["query"]
            assert e["exact_followup"].get(q,{}).get("certified") or any(
                max(v["max_plus"],v["max_minus"])<v["minimum_qualified"] for v in e["mt_certificate"][q])
    assert all(e["search_completion"].values())
    for c in e["controls"]:
        assert set(c["DP_LOCAL"])==set(c["target_names"])
    for suffix,tab,N in (("LABELS","Référence",51),("EVIDENCE","Chemins déterminants",e["decisive_path_records"])):
        book=load_workbook(out/f"{PREFIX}_{suffix}.xlsx",read_only=True)
        assert book[tab].max_row==N+1
        book.close()
    return dict(reads=len(ref),status_counts=dict(Counter(r["status"] for r in ref)),
                test_reads=len(core),test_blocks=12,test_class_counts=dict(Counter(r["label"] for r in core)))


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out",type=Path)
    cli.add_argument("--work",type=Path)
    cli.add_argument("--verify",action="store_true")
    args=cli.parse_args()
    out=args.out
    manifest=out/"freeze_manifest.json"
    if args.verify:
        frozen=json.loads(manifest.read_text())
        assert frozen["status"]==STATUS
        for key,root in [("outputs",out),("scripts",Path(__file__).parent),("inputs",Path("."))]:
            for name,expected in frozen[key].items():
                assert digest(root/name)==expected,name
        print("Gel vérifié, entrées, sorties et scripts.")
        return
    if manifest.exists():
        cli.error("Ce gel existe déjà. Utiliser --verify.")
    if args.work is None:
        cli.error("--work est requis pour créer le gel.")
    e=json.loads((out/"search_evidence.json").read_text())
    sentinels()
    coverage=check_package(out,e)
    essential=e["source_checks"]["sha256"]
    assert all(digest(Path(path))==sha for path,sha in essential.items())
    freeze=dict(status=STATUS, scope="B-référence opérationnelle post-base-calling, version 01",
                sealed_at_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                reference_inputs=[str(MT),str(NUC)],coverage=coverage,
                targeted_exact_controls=check_exact(args.work),
                versions={**e["command_versions"],"C++":subprocess.check_output(["g++","--version"],text=True).splitlines()[0]},
                official_predictions_opened=False,official_run_performed=False,
                inputs=essential,outputs={name:digest(out/name) for name in ARTIFACTS},
                scripts={p.name:digest(p) for p in sorted(Path(__file__).parent.iterdir()) if p.is_file()})
    dump(manifest,freeze)
    print(json.dumps(coverage,ensure_ascii=False))


if __name__=="__main__":
    main()
