"""Execute the ten frozen abstract fixtures through existing functions."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "identity_numt_v2_reference"))
from paths import score_metrics
from reference import decisions, exact_compare, split_structure
from run import validate_paf


def evaluate(fixtures, payload, rscript):
    stdout = subprocess.check_output([str(rscript), "--vanilla", str(HERE / "fixtures_native.R"),
                                      str(payload)], text=True)
    native = dict(line.split("\t", 1) for line in stdout.splitlines())
    spec = importlib.util.spec_from_file_location("locked_mt_normalizer", payload / "bin/align_circular_mtdna.py")
    circular = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(circular)
    results = []

    def row(fixture, expected, observed, passed, scope):
        results.append(dict(fixture=fixture["id"], entree=fixture["inputs"], regle=fixture["contract"],
                            attendu=expected, observe=observed,
                            conformite="PASS" if passed else "ÉCART",
                            portee_ecart=scope, echec_technique=False))

    for f in fixtures:
        case, inputs = f["id"], f["inputs"]
        if case in ("SW01", "SW02", "SW03", "SW04"):
            observed = []
            for x in inputs:
                m = x.get("M", x.get("P"))
                n = x.get("X", 0)
                d = sum(x.get("D_runs", []))
                a, b = "A"*(m+n) + "-"*d, "A"*m + "C"*n + "G"*d
                metrics, _ = score_metrics(a, b, x["L"])
                observed.append({k: metrics[k] for k in ("L", "P", "T", "I", "B", "C", "S32", "C1P", "C0")})
            if case == "SW01":
                expected = "C1-P faux à L=99. Priorité de longueur native malgré complex_flag."
                passed = not observed[0]["C1P"] and native[case] == "too_short_to_interpret"
                observed.append(native[case])
            elif case == "SW02":
                expected = "P=100, I=0,80, S32=0, C1-P vrai."
                passed = observed[0]["C1P"] and observed[0]["I"] == .8 and observed[0]["S32"] == 0
            elif case == "SW03":
                expected = "P=100, T=101, S32=−4, C1-P vrai avec une base query clippée."
                passed = (observed[0]["C1P"] and observed[0]["P"] == 100
                          and observed[0]["T"] == 101 and observed[0]["S32"] == -4)
            else:
                expected = "C1-P vrai aux deux longueurs. C0 vrai seulement à L=160."
                passed = [(v["C1P"], v["C0"]) for v in observed] == [(True, True), (True, False)]
            row(f, expected, observed, passed, "Qualification G1. La fixture SW01 teste aussi le classifieur natif.")
        elif case in ("SW05", "SW06"):
            base = dict(M=135, T=150, B=150, L=150, S32=270)
            expected = (["competitive_mt_nuclear", "uncertain"] if case == "SW05"
                        else ["uncertain", "mitochondrial_preferred"])
            observed = [dict(delta=x["delta_score"],
                             G1=exact_compare({**base, "S32":270+x["delta_score"]}, base),
                             production=native[f'AS{x["delta_score"]}']) for x in inputs]
            row(f, expected, observed, all(
                x["G1"] == x["production"] == y for x, y in zip(observed, expected)),
                "S32 et AS fournis séparément, avec I, C et B égaux.")
        elif case == "SW07":
            observed = []
            for x in inputs:
                assert x["supports_observed"] == 0
                controls = [{"target_names":["contrôle"], "DP_LOCAL":["contrôle"] if x["characterized"] else []}]
                decision = decisions({"retained_length":100}, "A"*100, [], [],
                                     {"completed":x["complete"], "capped":False}, controls, False)
                observed.append(decision["mt"])
            expected = ["UNKNOWN_SEARCH", "NEGATIVE_METHOD_BOUNDED"]
            row(f, expected, {"G1_mt":observed, "natif_flags_absents":native[case]},
                observed == expected and native[case] == "unmapped_both",
                "Le classifieur natif ne reçoit aucun indicateur de complétion. G1 teste ici le côté mt caractérisé.")
        elif case == "SW08":
            observed = []
            for x in inputs:
                u, v = x["exclusive"]
                overlap = x["overlap"]
                spans = [(0, u+overlap), (u, u+overlap+v)]
                if x["simple_alternative"]:
                    spans.append((0, x["L"]))
                paths = [dict(id=str(i), side="mt" if i==0 else "nuc", q0=a, qend=b,
                              resolved=range(a,b), P=b-a, S32=2*(b-a), A=0, C1P=b-a>=100,
                              methods=[], K_i=0, K_d=0) for i,(a,b) in enumerate(spans)]
                state, _, exclusive = split_structure(paths, x["L"])
                observed.append(dict(structure=state, exclusifs=exclusive))
            expected = ["STRUCTURE_INDETERMINEE", "STRUCTURE_INDETERMINEE",
                        "SPLIT_TEMOIN_NECESSITE_INDETERMINEE", "SIMPLE_ETAYEE"]
            row(f, expected, {"G1":observed, "natif_indicateur_multiple":native[case]},
                [x["structure"] for x in observed] == expected and native[case] == "complex_alignment",
                "Le split témoin G1 laisse la nécessité indéterminée. L’indicateur natif est fourni comme booléen.")
        elif case == "SW09":
            observed = []
            for x in inputs:
                start, end = x["unrolled"]
                left = x["gap_split0"]
                right = end-start-left-x["indel"]
                cs = f":{left}-{'a'*x['indel']}:{right}"
                length = left+right
                # Equivalent rotated coordinates, crossing the seam after left matches.
                line = "\t".join(map(str, ["probe", length, 0, length, x["strand"], "rotated",
                                            x["size"], 0, end-start, length, end-start, 60,
                                            "cs:Z:"+cs, "AS:i:64", "tp:A:P"]))
                parts = [s.split("\t") for s in circular.normalize(line, start, x["size"], x["accession"], "probe")]
                tags = [{t[:2]:t[5:] for t in p[12:]} for p in parts]
                ops = [op for tag in tags for op,_ in circular.units(tag["cs"])]
                m, _ = score_metrics("".join("-" if o=="D" else "A" for o in ops), "A"*len(ops), length)
                observed.append(dict(brin=x["strand"], cible=[p[7:9] for p in parts],
                                     query=[p[2:4] for p in parts], CIGAR=[t["cg"] for t in tags],
                                     S32=m["S32"], deletions=m["K_d"], AS=[int(t["AS"]) for t in tags],
                                     gap_unique=m["cigar"].count("D")==1,
                                     parcours_identique=list(circular.units(cs)) ==
                                     [unit for t in tags for unit in circular.units(t["cs"])]))
            passed = all(v["deletions"]==1 and v["gap_unique"] and v["parcours_identique"]
                         and v["S32"]==64 and v["AS"]==[64,0] and v["cible"]==[["16549","16569"],["0","20"]]
                         and v["query"]==([["0","20"],["20","39"]] if v["brin"]=="+" else [["19","39"],["0","19"]])
                         for v in observed)
            row(f, "Deux segments par brin, parcours reconstruit, une pénalité de délétion, AS parental compté une fois.",
                observed, passed, "PAF de fixture injecté directement à normalize, suivi d’un recomptage G1.")
        elif case == "SW10":
            observed = {k: v for k,v in native.items() if k.startswith(case)}
            expected = ("Norme souhaitée : rejeter ID/L/coordonnées invalides. Contrat natif : AS manquant "
                        "autorisé pour la proximité, L=NA au classifieur produit une erreur.")
            assert observed["SW10_AS"] == "competitive_mt_nuclear" and observed["SW10_L_classifier"].startswith("ERREUR:")
            for mode in ("mt", "nuc"):
                for field in ("L", "ID", "coord"):
                    assert not observed[f"SW10_{mode}_{field}"].startswith("ERREUR:")
            with TemporaryDirectory(prefix="idv2-fixture-paf-") as work:
                query = Path(work) / "fixture.fasta"
                query.write_text(">probe\n" + "A"*150 + "\n")
                paf = Path(work) / "fixture.paf"
                for field, leading in {
                    "L":["probe","NA","0","100"], "ID":["","150","0","100"],
                    "coord":["probe","150","30","10"], "AS":["probe","150","0","100"],
                }.items():
                    paf.write_text("\t".join([*leading,"+","ref","1000","0","100","100","100",
                                              "60","cg:Z:100M","cs:Z::100","tp:A:P"])+"\n")
                    try:
                        validate_paf(paf,query)
                    except ValueError:
                        observed[f"validation_Kaggle_{field}"] = "rejeté"
                    else:
                        observed[f"validation_Kaggle_{field}"] = "accepté"
            assert all(observed[f"validation_Kaggle_{field}"]=="rejeté" for field in ("L","ID","coord"))
            assert observed["validation_Kaggle_AS"]=="accepté"
            row(f, expected, observed, False,
                "Les deux parseurs acceptent les trois entrées malformées que le précontrôle Kaggle rejette. "
                "L’erreur contrôlée L=NA est attendue au classifieur.")
        else:
            raise ValueError(f"Fixture inconnue : {case}")
    assert len(results)==10
    return results


if __name__ == "__main__":
    source, payload, rscript = map(Path, sys.argv[1:])
    print(json.dumps(evaluate([json.loads(l) for l in source.read_text().splitlines()], payload, rscript),
                     ensure_ascii=False))
