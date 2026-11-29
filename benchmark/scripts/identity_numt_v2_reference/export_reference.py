"""Export canonical independent evidence, review views and descriptive coverage."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys

import Bio
import openpyxl

from inputs import CONS, digest, dump, fasta
from reference import CLASSES

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"identity_numt_v2"))
from verify import workbook


def write_jsonl(p,rows):
    p.write_text("".join(json.dumps(row,ensure_ascii=False,separators=(",",":"))+"\n" for row in rows))


def compressed_paths(p,rows):
    with p.open("wb") as fo, gzip.GzipFile(filename="",mode="wb",fileobj=fo,mtime=0) as gz:
        for row in rows:
            gz.write((json.dumps(row,ensure_ascii=False,separators=(",",":"))+"\n").encode())


def preference_proofs(work, reference, paths):
    """Validate sufficient bounds for preference in the primary comparison."""
    bound_file=work/"mt_preference.tsv"
    if not bound_file.exists():
        return []
    with bound_file.open() as source:
        bounds={x["query"]:x for x in csv.DictReader(source,delimiter="\t")}
    out=[]
    for r in reference:
        if (r["panel"],r["lot"],r["label"])!=("COEUR","TEST","nuclear_preferred"):
            continue
        b={k:int(v) for k,v in bounds[r["query"]].items() if k!="query"}
        L=r["L"]
        s=max(paths[p]["S32"] for p in r["nuc_best"])
        min_identity=Fraction(L,3*L-s)
        min_coverage=Fraction(s,2*L)
        invariance=(max(b["max_plus"],b["max_minus"])<b["minimum_high_identity"]==100*b["a"]
                    and min_identity-Fraction(b["b"],100)>=Fraction(2,100)
                    and min_coverage>=Fraction(9,10))
        out.append(dict(id=r["id"],query=r["query"],**b,nuclear_witness_S32=s,
                        nuclear_min_I=str(min_identity),nuclear_min_C=str(min_coverage),
                        invariant_nuclear_preference=invariance))
    return out


def export(work,out,reference,qp,ctrl,bounds,dp,counts,complete,followup):
    out.mkdir(exist_ok=True,parents=True)
    paths={p["id"]:p for v in qp.values() for p in v}
    preference=preference_proofs(work,reference,paths)
    evidence = {x for r in reference for a in ("mt_best","nuc_best","structure_paths") for x in r[a]}
    # Actual competing support and structure anchors are always kept. The canonical
    # compressed archive also preserves other qualifying candidates.
    usable_fields=["id","q","side","acc","strand","q0","qend","t0","tend_unrolled","cigar",
                   "M","X","A","K_i","K_d","P","T","I","B","C","S32","C1P","C0"]
    main_rows=[]
    for r in reference:
        a=[]
        for k in ("mt_best","nuc_best"):
            ps=[paths[i] for i in r[k]]
            for m in ("I","C","B","P","S32"):
                alternatives=sorted({p[m] for p in ps})
                a.append((alternatives[0] if len(alternatives)==1 else " / ".join(map(str,alternatives))) if alternatives else None)
        main_rows.append([r["id"],r["panel"],r["lot"],r["block"],r["origin"],r["L"],r["mt"],r["nuc"],
                          *a,r["structure"],r["label"],", ".join(r["admissible"]),r["status"],r["reason"],
                          ", ".join(r["mt_best"]+r["nuc_best"]+r["structure_paths"]),
                          r["query"],r["canonical_orientation"],", ".join(r["pairs"])])
    groups=defaultdict(list);blocks=defaultdict(list)
    for r in reference:
        groups[r["panel"],r["lot"]].append(r)
        blocks[r["panel"],r["lot"],r["block"]].append(r)
    statusnames=["ADJUDICATED","PARTIALLY_ADJUDICABLE","NON_ADJUDICABLE","INVALID_INPUT"]
    labels=Counter(r["label"] for r in reference if r["label"])
    def stats(items):
        c=Counter(r["status"] for r in items)
        return [len(items),*[c[s] for s in statusnames],c[statusnames[0]]/len(items)]
    workbook(out/"IDENTITY_NUMT_V2_REFERENCE_LABELS.xlsx",[
        ("Référence",["ID","Panneau","Lot","Bloc","Provenance_A","L","Support_mt","Support_nuc",
           *[f"{m}_{k}" for k in ("mt","nuc") for m in ("I","C","B","P","S32")],
           "Structure","Classe","Classes_admissibles","Adjudication","Motif","Preuves","Query_canonique",
           "Brin_retenu_vs_canonique","Contrastes"],main_rows),
        ("Panneaux",["Panneau","Lot","N",*statusnames,"Couverture"],
             [[*k,*stats(v)] for k,v in sorted(groups.items())]+[["TOTAL","TOUS",*stats(reference)]]),
        ("Blocs",["Panneau","Lot","Bloc","N",*statusnames,"Couverture"],
             [[*k,*stats(v)] for k,v in sorted(blocks.items())]),
        ("Classes et supports",["Classe","N total","N test","Blocs test","N dev","N contrôles mt","N défis"],[
            [cl,labels[cl],
             sum(r["label"]==cl for r in groups["COEUR","TEST"]),
             len({r["block"] for r in groups["COEUR","TEST"] if r["label"]==cl}),
             sum(r["label"]==cl for r in groups["COEUR","DEV"]),
             sum(r["label"]==cl and r["panel"]=="CONTROLE_MT" for r in reference),
             sum(r["label"]==cl and r["panel"]=="DEFI" for r in reference)] for cl in CLASSES]),
        ("Contrastes",["A","B","Panneau A","Panneau B","Comparaison ponctuelle possible"],[
            [r["id"],k,r["panel"],p["panel"],bool(r["label"] and p["label"])]
            for r in reference for k in r["pairs"] for p in reference if p["id"]==k]),
    ])
    core=groups["COEUR","TEST"]
    coreblocks=[v for k,v in blocks.items() if k[:2]==("COEUR","TEST")]
    core_point=[r for r in core if r["label"]]
    assert len(core)==20 and len(coreblocks)==12
    boundrows=[[q,v["a"],v["max_plus"],v["max_minus"],v["minimum_qualified"],
                max(v["max_plus"],v["max_minus"])<v["minimum_qualified"]]
              for q,rs in bounds.items() for v in rs]
    commands={p.stem:p.read_text().strip() for p in work.glob("*.command")}
    searches=[]
    for q in fasta((work/"queries.fasta").read_text()):
        subset=qp[q]
        searches.append([q, "ACHEVÉ","ACHEVÉ","ACHEVÉ_CONTRE_CATALOGUE",
                         dp[q]["completed"],dp[q]["capped"],dp[q]["multiplicity_tiles"],
                         sum(x["side"]=="mt" and x["C1P"] for x in subset),
                         sum(x["side"]=="nuc" and x["C1P"] for x in subset)])
    workbook(out/"IDENTITY_NUMT_V2_REFERENCE_EVIDENCE.xlsx",[
        ("Chemins déterminants",usable_fields+["Découverte","Coordonnées"],[
            [*[v[k] for k in usable_fields],", ".join(v["methods"]),"0-based demi-ouverts. Query canonique; mt déroulé."]
            for k,v in paths.items() if k in evidence]),
        ("Alternatives et structure",["ID","Classe","Admissibles","Motif","Chemins mt ex æquo","Chemins nuc ex æquo",
          "Structure","Chemins structuraux","Contributions exclusives"],[
             [r["id"],r["label"],", ".join(r["admissible"]),r["reason"],
              ", ".join(r["mt_best"]),", ".join(r["nuc_best"]),r["structure"],
              ", ".join(r["structure_paths"]),str(r["exclusive"])] for r in reference]),
        ("Complétion par query",["Query","BLAST mt","BLAST GRCh38","LAST fenêtres","DP mt","Cap DP","Tuiles capées",
                                "N chemins mt C1-P","N chemins nuc C1-P"],searches),
        ("Bornes DP mt",["Query","a","Max +","Max −","Minimum C1P","Certificat négatif"],boundrows),
        ("DP exact ciblé",["Query","Tuiles couvertes","Tuiles résolues par exact","Max résiduel 5M−4T","Certificat"],[
            [q,len(v["tiles"]),sum("exact_max" in t for t in v["tiles"]),
             max(t["exact_max"] for t in v["tiles"] if "exact_max" in t),v["certified"]]
            for q,v in followup.items()]),
        ("Invariance cœur test",["ID","Query","Borne mt %","Bonus a","Max +","Max −","Minimum au seuil",
          "S32 témoin nuc","Borne I nuc","Borne C nuc","Préférence invariante"],[list(v.values()) for v in preference]),
        ("Sensibilité",["Contrôle","Loci attendus","Construction","BLAST brut","BLAST recadré","LAST brut","LAST recadré","DP 2 profils"],
         [[c["id"],", ".join(c["target_names"]),json.dumps(c["one_path"]),
            *[", ".join(c[k]) for k in ("BLAST_RAW","BLAST_CLIP","LAST_RAW","LAST_CLIP","DP_LOCAL")]] for c in ctrl]),
        ("Paramètres",["Méthode","Commande"],sorted(commands.items())),
    ])
    write_jsonl(out/"reference.jsonl",reference)
    compressed_paths(out/"verified_paths.jsonl.gz",paths.values())
    evidence_summary=dict(
        source_checks=json.loads((work/"source_checks.json").read_text()),
        search_completion=complete, counts=counts, query_stats=searches, DP_tiled=dp,
        mt_certificate={k:v for k,v in bounds.items()}, exact_followup=followup,
        core_preference_proofs=preference, controls=ctrl,
        query_map=json.loads((work/"query_map.json").read_text()), commands=commands,
        command_versions=dict(blast=(work/"blast.version").read_text().strip(),
                              last=(work/"last.version").read_text().strip(),
                              Bio=Bio.__version__,Python=sys.version.split()[0],
                              openpyxl=openpyxl.__version__),
        intermediate_sha256={p.name:digest(p) for p in work.glob("*.out")},
        counter_window_count=len(json.loads((work/"counter_windows.json").read_text())),
        counter_sha256=digest(work/"counter_library.fasta"),
        total_path_records=len(paths),decisive_path_records=len(evidence),
        rule="No benchmark production output used. Query canonical orientation is explicitly remapped.",
    )
    dump(out/"search_evidence.json",evidence_summary)
    summary=dict(
        panels={" / ".join(k):stats(v) for k,v in sorted(groups.items())}, total=stats(reference),
        metrics_keys=["N",*statusnames,"read_coverage"],
        core_test=dict(test_reads=len(core),n_point=len(core_point),n_blocks=len(coreblocks),
                       n_blocks_point=sum(any(r["label"] for r in v) for v in coreblocks),
                       coverage_block=sum(stats(v)[-1] for v in coreblocks)/len(coreblocks),
                       reasons=dict(Counter(r["reason"] for r in core if not r["label"])),
                       classes=dict(Counter(r["label"] for r in core_point))),
        classes=dict(labels),support_states=dict(Counter((r["mt"]+"/"+r["nuc"]) for r in reference)),
        allocated_unresolved=[{"id":r["id"],"panel":r["panel"],"lot":r["lot"],"reason":r["reason"],
                               "classes":r["admissible"]} for r in reference if not r["label"]],
        paths=len(paths),controls=[{k:(len(v) if isinstance(v,list) else v) for k,v in r.items()} for r in ctrl],
    )
    dump(work/"summary.json",summary)
    print(json.dumps(summary,ensure_ascii=False),flush=True)
