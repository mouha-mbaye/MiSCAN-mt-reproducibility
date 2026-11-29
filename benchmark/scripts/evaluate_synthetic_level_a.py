#!/usr/bin/env python3
"""Evaluate the locked post-base-calling synthetic benchmark; never generate truth."""
import argparse
import collections
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import datetime
import resource
import sys

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "benchmark/results/synthetic_performance"
LOCKS = {
    "benchmark/config/benchmark.yml": "34438c60552772a962d3ffac979b5de46e10c78916ae04392dbb22b90e760e68",
    "benchmark/truth/read_truth.tsv": "142c2b634a91ec7c6027735be72160640dc1dfd3061b791f7abd681a4be4060a",
    "benchmark/truth/synthetic_truth.tsv": "d6d0c3f2209952858bd7d6321c3d1e9bb92173464e1ad2489337f276aa8788de",
}
FASTA = "benchmark/synthetic/basecalled_reads/synthetic_reads.fasta"
QUALITIES = "benchmark/synthetic/basecalled_reads/synthetic_qualities.tsv"
REFERENCE = "assets/reference/NC_012920.1.fasta"
NUCLEAR = "assets/reference/grch38/GRCh38.p14.primary_assembly.nuclear_only.mmi"
PROTECTED = tuple(LOCKS) + (FASTA, QUALITIES, REFERENCE, NUCLEAR, "mtdna-sanger.sif",
    "benchmark/config/heteroplasmy_screen_frozen_v3.yml", "config/variant_calling.yml",
    "R/trimming.R", "R/alignment.R", "R/numt_screen.R", "R/variant_calling.R",
    "R/analytical_eligibility.R", "bin/summarize_alignment.R", "bin/summarize_numt_screen.R",
    "bin/call_variants.R", "bin/run_alignment.sh", "bin/run_numt_alignment.sh",
    "benchmark/scripts/benchmark_generator.R")
SCOPE = "post-base-calling synthetic benchmark"
CALLABLE = {"reference", "variant", "deletion"}

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def table(path):
    with open(path, newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def write(path, rows, fields=None):
    rows = list(rows)
    with open(path, "w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def fasta(path):
    result = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            assert key not in result
            result[key] = ""
        else:
            result[key] += line.upper()
    return result

def safe(n, d):
    return n / d if d else "NA"

def f1(tp, fp, fn):
    # Undefined precision or recall stays undefined, including an absent class.
    return safe(2 * tp, 2 * tp + fp + fn) if tp + fp and tp + fn else "NA"

def audit():
    for p, expected in LOCKS.items():
        assert sha(ROOT / p) == expected, f"Protected truth/config mismatch: {p}"
    reads = table(ROOT / "benchmark/truth/read_truth.tsv")
    truth = table(ROOT / "benchmark/truth/synthetic_truth.tsv")
    metadata = table(ROOT / QUALITIES)
    seq = fasta(ROOT / FASTA)
    ref = next(iter(fasta(ROOT / REFERENCE).values()))
    assert len(reads) == len(metadata) == len(seq) == 800 and len(truth) == 880
    rm = {r["synthetic_read_id"]: r for r in reads}
    qm = {r["synthetic_read_id"]: r for r in metadata}
    assert len(rm) == len(qm) == 800 and set(rm) == set(qm) == set(seq)
    assert len({r["synthetic_subject_id"] for r in reads}) == 700
    assert len({r["scenario"] for r in reads}) == 35
    assert len({(t["synthetic_read_id"],t["reference_position"]) for t in truth}) == 880
    events = collections.defaultdict(dict)
    for t in truth:
        if t["reference_position"] != "NA":
            p = int(t["reference_position"])
            assert 1 <= p <= len(ref) and t["reference_base"] == ref[p - 1]
            events[t["synthetic_read_id"]][p] = t
    # Independent base-by-base audit of EXISTING linear/circular mtDNA fixtures.
    # No alignment result, expected classification, or observed calls define this space.
    space = {}; raw_positive = []; positives = []; low_quality = []
    for id, m in qm.items():
        s = seq[id]; q = list(map(int,m["qualities"].split(",")))
        assert len(s) == len(q)
        if m["source_origin"] != "mtDNA":
            continue
        if m["strand"] == "-":
            s = s.translate(str.maketrans("ACGTN","TGCAN"))[::-1]; q = q[::-1]
        positions = [(int(m["reference_start"]) - 1 + i) % len(ref) + 1 for i in range(len(s))]
        assert positions[-1] == int(m["reference_end"])
        space[id] = {p:(b,qual) for p,b,qual in zip(positions,s,q)}
        for p,b in zip(positions,s):
            if b != ref[p-1]:
                assert p in events[id], "Unregistered fixture difference; FP universe not established"
                assert events[id][p]["alternate_base"] == b
        for p,t in events[id].items():
            if t["variant_type"] in ("substitution","discordant_substitution","ambiguous"):
                assert space[id][p][0] == t["alternate_base"]
                assert t["alternate_base"] != t["reference_base"]
            if t["expected_variant"] == "TRUE" and t["expected_callable"] == "TRUE" and t["variant_type"] == "substitution":
                raw_positive.append(t)
                # Before observing outcomes, exclude the audited deliberately poor
                # input-quality events, despite their inconsistent callable labels.
                (positives if space[id][p][1] >= 20 else low_quality).append(t)
    assert len(raw_positive) == 300 and len(positives) == 260 and len(low_quality) == 40
    assert {t["scenario"] for t in low_quality} == {"D05","D06"}
    # Positional labels are sparse but authoritative, including NUMT-scenario mt
    # sentinels and the defined mt segment sentinel in the chimeric scenario.
    call_truth = [t for t in truth if t["reference_position"] != "NA"]
    assert len(call_truth) == 820
    # Existing repetitive indel fixtures actually have reference sequence bytes.
    for m in metadata:
        if m["scenario"] in ("D14","D15"):
            assert all(b == ref[p-1] for p,(b,q) in space[m["synthetic_read_id"]].items())
    return dict(reads=reads, truth=truth, metadata=metadata, rm=rm, qm=qm, space=space,
                events=events, positives=positives, raw_positive=raw_positive,
                low_quality_positive=low_quality,call_truth=call_truth, ref=ref)

def groups(a):
    yield "overall", "ALL", set(a["rm"])
    for locus in ("DLOOP","MTCYB","NUMT"):
        yield "locus", locus, {k for k,v in a["rm"].items() if v["locus"] == locus}
    for scenario in sorted({v["scenario"] for v in a["reads"]}):
        yield "scenario", scenario, {k for k,v in a["rm"].items() if v["scenario"] == scenario}

def aggregate(native, destination, include_identity=True):
    a = audit(); destination.mkdir(parents=True, exist_ok=True)
    observed = table(native / "positions.tsv")
    identity = table(native / "identity.tsv") if include_identity else []
    obs = {(r["read_id"],int(r["reference_position"])):r for r in observed}
    assert len(obs) == len(observed)
    assert all(k[0] in a["rm"] and 1 <= k[1] <= 16569 for k in obs)
    im = {r["filename"][:-4]:r for r in identity}
    if include_identity: assert len(im) == 800 and set(im) == set(a["rm"])
    eligible_ids = {id for id,m in a["rm"].items() if m["locus"] in ("DLOOP","MTCYB") and m["true_source_origin"] == "mtDNA"}
    def recovered(t):
        o = obs.get((t["synthetic_read_id"],int(t["reference_position"])),{})
        return o.get("call_status") == "variant" and o.get("variant_type") == "substitution" and o.get("reference_base") == t["reference_base"] and o.get("observed_base") == t["alternate_base"]
    # Exhaustive FP space: original mtDNA D/C sequence span, unambiguous bases,
    # raw Q>=20, excluding truth-labelled non-callable sites and registered events
    # ineligible for the primary endpoint (indel, discordant, low quality).
    # A wrong allele at an eligible positive is an FP as well as an FN.
    positive_keys = {(t["synthetic_read_id"],int(t["reference_position"])) for t in a["positives"]}
    fp = collections.Counter(); fp_space = collections.Counter(); outside = collections.Counter()
    evaluated_keys=set()
    for id in eligible_ids:
        for p,(b,q) in a["space"][id].items():
            t = a["events"][id].get(p)
            if b not in "ACGT" or q < 20:
                continue
            if t and (t["expected_callable"] == "FALSE" or (t["variant_type"] != "reference_sentinel" and (id,p) not in positive_keys)):
                continue
            fp_space[id] += 1
            evaluated_keys.add((id,p))
            o = obs.get((id,p),{})
            if o.get("call_status") == "variant" and o.get("variant_type") == "substitution":
                expected = t["alternate_base"] if (id,p) in positive_keys else None
                if o["observed_base"] != expected or o["reference_base"] != a["ref"][p-1]:
                    fp[id] += 1
    for (id,p),o in obs.items():
        if (id,p) not in evaluated_keys and o["call_status"] == "variant" and o["variant_type"]=="substitution": outside[id] += 1
    snv=[]; call=[]; scenario_rows=[]
    for level,name,ids in groups(a):
        pos=[t for t in a["positives"] if t["synthetic_read_id"] in ids]
        tp=sum(recovered(t) for t in pos); fn=len(pos)-tp; fps=sum(fp[id] for id in ids)
        s=dict(scope=level,group=name,expected_positive=len(pos),TP=tp,FP=fps,FN=fn,
               truth_flag_positive=sum(t['synthetic_read_id'] in ids for t in a['raw_positive']),
               excluded_low_quality_positive=sum(t['synthetic_read_id'] in ids for t in a['low_quality_positive']),
               sensitivity=safe(tp,tp+fn),PPV=safe(tp,tp+fps),F1=f1(tp,fps,fn),
               fp_evaluation_positions=sum(fp_space[id] for id in ids),
               outside_space_observed_snvs=sum(outside[id] for id in ids),
               metric_note="NA when denominator absent; NUMT scenarios not an SNV endpoint",benchmark_scope=SCOPE)
        snv.append(s)
        ct=[t for t in a["call_truth"] if t["synthetic_read_id"] in ids]
        c=collections.Counter()
        for t in ct:
            expected=t["expected_callable"]=="TRUE"
            actual=obs.get((t["synthetic_read_id"],int(t["reference_position"])),{}).get("call_status") in CALLABLE
            c[(expected,actual)]+=1
        tp,tn,fp_c,fn=c[True,True],c[False,False],c[False,True],c[True,False]
        recall=safe(tp,tp+fn); specificity=safe(tn,tn+fp_c)
        cb=dict(scope=level,group=name,n_positions=len(ct),TP_callable=tp,TN_callable=tn,
                FP_callable=fp_c,FN_callable=fn,accuracy=safe(tp+tn,len(ct)),
                callable_recall=recall,specificity=specificity,
                balanced_accuracy=(recall+specificity)/2 if recall!="NA" and specificity!="NA" else "NA",
                metric_note="NA if required expected class absent",benchmark_scope=SCOPE)
        call.append(cb)
        if level=="scenario":
            scenario_rows.append(dict(scenario=name,locus=a["rm"][next(iter(ids))]["locus"],n_reads=len(ids),
                snv_expected_positive=s["expected_positive"],snv_TP=s["TP"],snv_FP=s["FP"],snv_FN=s["FN"],
                callable_positions=len(ct),callability_correct=tp+tn,
                identity_correct=sum(a["rm"][id]["expected_identity_category"]==im[id]["identity_class"] for id in ids) if include_identity else "NA",
                identity_status="COMPLETE" if include_identity else "PENDING_RESOURCE_DEPENDENT_EXECUTION",
                benchmark_scope=SCOPE))
    if not include_identity:
        write(destination/"synthetic_snv_performance.tsv",snv)
        write(destination/"synthetic_callability_performance.tsv",call)
        write(destination/"synthetic_scenario_performance.tsv",scenario_rows)
        return snv,call,[]
    classes=sorted({r["expected_identity_category"] for r in a["reads"]}|{r["identity_class"] for r in identity})
    strata={"overall":set(im),"mitochondrial_origin":{k for k,v in a["rm"].items() if v["true_source_origin"]=="mtDNA"},
            "nuclear_origin":{k for k,v in a["rm"].items() if v["true_source_origin"]=="nuclear"},
            "competitive_chimeric_complex":{k for k,v in a["rm"].items() if v["scenario"] in ("N03","N06")}}
    confusion=[]; per_class=[]; identity_summary=[]
    for stratum,ids in strata.items():
        cm=collections.Counter((a["rm"][id]["expected_identity_category"],im[id]["identity_class"]) for id in ids)
        valid_f1=[]
        for expected in classes:
            for actual in classes:
                confusion.append(dict(stratum=stratum,expected_class=expected,observed_class=actual,n=cm[expected,actual],benchmark_scope=SCOPE))
            support=sum(cm[expected,x] for x in classes); predicted=sum(cm[x,expected] for x in classes); tp=cm[expected,expected]
            f=f1(tp,predicted-tp,support-tp)
            if support and f!="NA": valid_f1.append(f)
            per_class.append(dict(stratum=stratum,identity_class=expected,support=support,predicted=predicted,TP=tp,
                recall=safe(tp,support),precision=safe(tp,predicted),F1=f,
                reason=";".join((["no_expected_support"] if not support else [])+(["no_predicted_support"] if not predicted else [])) or "defined",benchmark_scope=SCOPE))
        n_supported=sum(sum(cm[x,y] for y in classes)>0 for x in classes)
        identity_summary.append(dict(stratum=stratum,n_reads=len(ids),correct=sum(cm[c,c] for c in classes),
            accuracy=safe(sum(cm[c,c] for c in classes),len(ids)),
            macro_F1=sum(valid_f1)/n_supported if n_supported and len(valid_f1)==n_supported else "NA",
            mean_F1_defined_classes=safe(sum(valid_f1),len(valid_f1)),defined_F1_classes=len(valid_f1),expected_classes=n_supported,
            reason="macro_F1 undefined if any expected class has undefined F1; partial mean is not macro_F1",benchmark_scope=SCOPE))
    write(destination/"synthetic_snv_performance.tsv",snv)
    write(destination/"synthetic_callability_performance.tsv",call)
    write(destination/"synthetic_identity_confusion_matrix.tsv",confusion)
    write(destination/"synthetic_identity_per_class_metrics.tsv",per_class)
    write(destination/"synthetic_identity_summary.tsv",identity_summary)
    write(destination/"synthetic_scenario_performance.tsv",scenario_rows)
    return snv,call,identity_summary

def run(command, log, output=None):
    journal = log.parent / "execution_journal.jsonl"
    def record(status, **extra):
        row = dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                   command=command,status=status,**extra)
        with open(journal,"a") as stream:
            stream.write(json.dumps(row)+"\n"); stream.flush(); os.fsync(stream.fileno())
        print(status, log.name, flush=True)
    # Bound address space so an unexpectedly large index cannot consume all host
    # memory. This is an execution guard, not an alignment parameter adjustment.
    def limit():
        resource.setrlimit(resource.RLIMIT_AS,(9*1024**3,9*1024**3))
    record("START", address_space_limit_bytes=9*1024**3)
    with open(log,"w") as stream:
        target = open(output,"w") if output else stream
        try:
            p=subprocess.run(["/usr/bin/time","-v"]+command,cwd=ROOT,stdout=target,
                             stderr=stream,preexec_fn=limit)
        finally:
            if output: target.close()
    record("PASS" if p.returncode==0 else "FAIL",exit_code=p.returncode)
    if p.returncode: raise RuntimeError(f"Execution failed; inspect {log}; exit={p.returncode}")

def report_mt():
    """Endpoint-specific report; identity evidence is deliberately not opened."""
    subprocess.run([sys.executable,'tests/test_synthetic_performance.py','--mt-only'],
                   cwd=ROOT,check=True,env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1'})
    for name in ('prepare','mt','observe_mt'):
        for p,h in json.loads((OUT/'native'/(name+'.complete.json')).read_text()).items():
            assert sha(OUT/'native'/p)==h
    snv=table(OUT/'synthetic_snv_performance.tsv')
    call=table(OUT/'synthetic_callability_performance.tsv')
    s,c=snv[0],call[0]
    assert int(s['TP'])+int(s['FN'])==260
    assert sum(int(c[k]) for k in ('TP_callable','TN_callable','FP_callable','FN_callable'))==820
    def md(rows,fields):
        return '| '+' | '.join(fields)+' |\n| '+' | '.join('---' for _ in fields)+' |\n'+''.join(
            '| '+' | '.join(str(r[k]) for k in fields)+' |\n' for r in rows)
    def pct(v): return 'NA' if v=='NA' else f'{float(v)*100:.4f}%'
    integrity=table(OUT/'synthetic_input_integrity.tsv')
    assert all(x['sha256_before']==x['sha256_after'] for x in integrity)
    text=f'''# Level-A synthetic performance evaluation

**post-base-calling synthetic benchmark**

## Endpoint status

- SNV: **COMPLETE / CERTIFIED** by the dedicated endpoint tests.
- CALLABILITY: **COMPLETE / CERTIFIED** by the dedicated endpoint tests.
- IDENTITY: **PENDING_RESOURCE_DEPENDENT_EXECUTION**.

Certification refers to audited computational scoring and reproducibility, not
biological or clinical validation. The failed nuclear alignment is not interpreted
as absent nuclear hits. No nuclear alignment was rerun for these endpoints.

## Scope and independent observations

The locked benchmark comprises 800 synthetic reads, 700 synthetic subjects and
35 scenarios: 15 D-loop, 14 MT-CYB, six identity/competition scenarios; 20 replicates
per scenario; seed 20260809. It starts after primary base calling. These results
do not measure raw AB1 processing, chromatogram base calling or Sanger chemistry.
No patient, PHFinder or Castillo input was accessed.

The completed Mott preparation and mitochondrial minimap2 alignment were reused
after verifying their completion-marker hashes. No alignment or trimming was
repeated. The adapter extracts the unchanged production PAF parser and calls the
current `alignment_to_observations()` function on existing trimmed sequences and
qualities. Reverse complementation occurs once according to the alignment strand.
The configured Mott cutoff remains 0.02 and the base-level threshold remains Q20.
Per-read overlapping-segment preference is unchanged. These are **read-level
component endpoints**, before subject eligibility and reconciliation, not final
subject-level retained-variant performance. They do not require the nuclear
identity endpoint. The R `observe_mt` branch never reads nuclear observations.

## Audited SNV universe and formulas

The unit is a synthetic read × reference position × exact REF/ALT. The original
flags expected_variant=TRUE, expected_callable=TRUE and variant_type=substitution
select 300 events. Forty D05/D06 events have actual Q9–14 input quality despite
TRUE callable labels. As specified before outcomes, these deliberately poor-edge
events remain outside the primary SNV denominator, not caller false negatives.
The primary denominator is **260: 140 D-loop and 120 MT-CYB**. D08/C10 remain
excluded by original truth flags; nuclear/NUMT scenarios contribute no primary
SNV events. All original truth labels remain intact for the callability endpoint.

The conditional exhaustive FP universe is the previously audited source-span
space of mitochondrial D/C reads, restricted to ACGT input bases with Q≥20,
excluding labelled non-callable sites and registered non-primary events. Every
fixture difference was verified against rCRS and its registered event, with
stochastic substitutions disabled. No negative truth was invented. A definitive
unexpected substitution in that universe is FP. A wrong REF/ALT at an eligible
positive is both FN and FP. Calls outside **any** boundary of this universe
(including registered excluded events, quality exclusions, out-of-span positions
and non-SNV NUMT scenarios) are counted separately, never silently labelled FP.

Sensitivity=TP/(TP+FN), PPV=TP/(TP+FP), F1=2TP/(2TP+FP+FN) when its component
denominators exist. Metrics with absent denominators are NA, not zero. PPV/F1 are
conditional on this audited universe and are not diagnostic accuracy measures.

{md([r for r in snv if r['scope']!='scenario'],['group','expected_positive','TP','FP','FN','sensitivity','PPV','F1','fp_evaluation_positions','outside_space_observed_snvs'])}

## Audited callability universe and formulas

The unit is a truth-defined synthetic read × mitochondrial reference position:
**820 rows, 720 expected callable, 100 expected non-callable**. Sixty nuclear rows
with NA mitochondrial position are excluded. This is a sparse event/sentinel
universe, not every sequenced base or a genome-wide denominator. NUMT-scenario
mitochondrial/chimeric sentinels are included, explicitly stratified as NUMT.
Observed reference, variant or deletion statuses are callable; a missing/trimmed
position is not callable. The original expected_callable labels are used unchanged.

Accuracy=(TP+TN)/N; callable recall=TP/(TP+FN); specificity=TN/(TN+FP);
balanced accuracy=(recall+specificity)/2. Specificity concerns these deliberately
non-callable synthetic labels, not biological negatives. An absent positive or
negative denominator yields NA for the affected metric and balanced accuracy.

{md([r for r in call if r['scope']!='scenario'],['group','n_positions','TP_callable','TN_callable','FP_callable','FN_callable','accuracy','callable_recall','specificity','balanced_accuracy'])}

## Scenario findings and limitations

All 35 scenarios are represented in synthetic_scenario_performance.tsv; full
scenario metrics are in the two endpoint TSVs. No identity count is fabricated:
scenario identity_correct remains NA with the explicit pending status.

Observed residuals: all 40 primary SNV false negatives are D11/D12 (20 each).
The affected 16569/1 target positions are absent from the retained alignment
observations even though both scenarios have circular_split_primary alignments.
These remain false negatives, not quality exclusions. The 39 additional observed
SNVs outside the conditional scoring universe are D08 (19) and C14 (20);
they are not labelled false positives. Callability FN comprise D05/D06 (40),
D11/D12 (40) and C13 (40); FP comprise D08 (19) and N05 (20).

- D05/D06: low-quality edge events are excluded only from primary SNV recovery;
  their original TRUE callability labels remain evaluated.
- D08: FALSE callable labels can disagree with current Q20 observations.
- C13: both existing reads have low-quality profiles despite a description of
  one callable read, while both sentinel labels are TRUE.
- D14/D15: existing sequence bytes are reference-identical, not actual indels.
  Their callability labels remain evaluated; no indel-recovery claim is supported.
- D09/C11 test ambiguity; D10–D12 circular origin; C07 moderate and C10 low quality.
  A deterministic circular-coordinate function test does not guarantee an aligner
  retains every origin-adjacent base. No mismatch prompted retuning or truth repair.
- Replicate quality realizations on repeated fixed sequence designs do not establish
  independent biological generalization. Callability disagreement includes frozen
  label/fixture inconsistencies and must not all be attributed to software defects.
- The identity-screen endpoint and any claim of complete NUMT exclusion remain
  unsupported by this partial evaluation. No heteroplasmy rule was evaluated or changed.

## Manuscript-facing results

For the **post-base-calling synthetic benchmark**, the primary SNV set contained
260 analytically evaluable substitutions (140 D-loop, 120 MT-CYB): **TP={s['TP']},
FP={s['FP']}, FN={s['FN']}**. Recovery sensitivity was **{pct(s['sensitivity'])}**,
conditional PPV **{pct(s['PPV'])}**, F1 **{s['F1']}**.

Synthetic callability recovery was evaluated at 820 truth positions: **TP={c['TP_callable']},
TN={c['TN_callable']}, FP={c['FP_callable']}, FN={c['FN_callable']}**; accuracy
**{pct(c['accuracy'])}**, callable recall **{pct(c['callable_recall'])}**, specificity
**{pct(c['specificity'])}**, balanced accuracy **{pct(c['balanced_accuracy'])}**.

Identity: **PENDING_RESOURCE_DEPENDENT_EXECUTION**; no accuracy or macro-F1 is reported.
Detailed scenarios, outside-universe calls, quality exclusions and deterministic
software checks belong in Supplementary material. The conditional SNV scope and
fixture-label inconsistencies must accompany any main-text summary.

## Validation, provenance and files

`python tests/test_synthetic_performance.py --mt-only` validates locks, exact
260/140/120 and 820/720/100 denominators, confusion totals, input-access restrictions,
and byte-identical repeated scoring. Identity assertions are explicitly skipped
as resource-dependent, not passed. The synthetic function checks remain 13/13.
The previously successful preparation and mt PAF hashes are unchanged. The failed
nuclear PAF/log remain untouched and unused. Current scientific source and protected
config/truth hashes are unchanged; no staging, commit or figure generation occurred.

The prior sandbox preparation exit 255 and nuclear signal 11 / exit 139 remain
documented in native logs. The latter reached 9,308,472 KiB RSS under a 9-GiB address
space cap. No definitive explanation of earlier session interruptions is inferred.
Neither resource failure invalidates the independent mitochondrial component scores.

Commands for this endpoint completion (all exit 0):

- `python benchmark/scripts/evaluate_synthetic_level_a.py --score-mt`
  (only existing-PAF observation extraction; no alignment invocation).
- `python tests/test_synthetic_performance.py --mt-only` (including wrong-allele
  scoring fault injection in temporary memory/output, never altered truth/fixtures).
- `Rscript tests/test_synthetic_software_verification.R` (13/13).
- `Rscript tests/test_variant_calling.R`.
- `Rscript tests/test_trimming.R`.
- `python benchmark/scripts/evaluate_synthetic_level_a.py --report-mt`
  (reruns the endpoint certification test before issuing this report).
- `git diff --check`.

Identity tests are explicitly skipped, not converted into successful empty outputs.
New result files in this continuation: synthetic_snv_performance.tsv,
synthetic_callability_performance.tsv and synthetic_scenario_performance.tsv.
Updated evaluation files: benchmark/scripts/evaluate_synthetic_level_a.py,
benchmark/scripts/observe_synthetic_level_a.R, tests/test_synthetic_performance.py,
this report and synthetic_performance_manifest.tsv. New local native evidence is
positions.tsv, alignment.tsv, observe_mt.log and observe_mt.complete.json;
execution_journal.jsonl and result_inventory.tsv are updated. These are all
evaluation artefacts, not changes to the analytical pipeline.

Before/after config/truth SHA256:

{md([r for r in integrity if r['path'] in LOCKS],['path','sha256_before','sha256_after'])}

Output tables and their SHA256 identities are recorded in
synthetic_performance_manifest.tsv. Local native evidence stays in ignored native/.
The manifest excludes its own hash. The existing repository ignore rule also
keeps these result candidates local until explicitly reviewed for versioning.

## Future Figure 4 (not generated)

A: overall/locus SNV metrics with TP/FP/FN and denominators. B: the overall 2×2
callability confusion matrix. C: reserve identity classification until completed;
do not show a zero matrix for the pending endpoint. Detailed scenarios remain
Supplementary. No figure was rendered in this task.
'''
    (ROOT/'benchmark/reports/synthetic_level_a_performance_report.md').write_text(text)
    native=OUT/'native'
    write(native/'result_inventory.tsv',[dict(relative_path=str(p.relative_to(native)),
        size_bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(native.iterdir())
        if p.is_file() and p.name!='result_inventory.tsv'])
    paths=[p for p in OUT.iterdir() if p.is_file() and p.name!='synthetic_performance_manifest.tsv']
    paths += [ROOT/p for p in ('benchmark/scripts/evaluate_synthetic_level_a.py',
        'benchmark/scripts/observe_synthetic_level_a.R','tests/test_synthetic_performance.py',
        'tests/test_synthetic_software_verification.R','benchmark/reports/synthetic_level_a_performance_report.md')]
    paths.append(native/'result_inventory.tsv')
    write(OUT/'synthetic_performance_manifest.tsv',[dict(artifact=str(p.relative_to(ROOT)),
        size_bytes=p.stat().st_size,sha256=sha(p),snv_status='COMPLETE / CERTIFIED',
        callability_status='COMPLETE / CERTIFIED',identity_status='PENDING_RESOURCE_DEPENDENT_EXECUTION',
        benchmark_scope=SCOPE) for p in sorted(paths)])

def report():
    """Render only aggregate findings; never modify source evidence."""
    s=table(OUT/"synthetic_snv_performance.tsv")
    c=table(OUT/"synthetic_callability_performance.tsv")
    identity=table(OUT/"synthetic_identity_summary.tsv")
    classes=table(OUT/"synthetic_identity_per_class_metrics.tsv")
    integrity=table(OUT/"synthetic_input_integrity.tsv")
    assert all(x.get("sha256_after")==x["sha256_before"] for x in integrity)
    def md(rows,keys):
        return "| "+" | ".join(keys)+" |\n| "+" | ".join("---" for _ in keys)+" |\n"+"".join(
            "| "+" | ".join(str(r[k]) for k in keys)+" |\n" for r in rows)
    def percent(v): return "NA" if v=="NA" else f"{float(v)*100:.2f}%"
    text=f"""# Level-A synthetic performance evaluation

## Scope and evaluation audit

This is a **post-base-calling synthetic benchmark**: 800 reads, 700 synthetic subjects,
35 scenarios (15 D-loop, 14 MT-CYB, six identity/competition scenarios), 20 replicates
per scenario, seed 20260809. Neither raw AB1 performance, Sanger chemistry nor primary
chromatogram base calling is evaluated. No patient or external-study inputs were used.
The existing sequences and quality vectors were consumed without regeneration.

The pre-observation audit is `benchmark/results/synthetic_performance/evaluation_universe.md`.
SNV unit: read × reference position × exact REF/ALT. The truth flags select 300
substitutions. Forty D05/D06 events have actual Q9–14, despite TRUE callable labels;
their design is deliberately poor read ends. In accordance with the requested
non-callable-event exclusion, the primary analytically expected denominator is
**260** (140 D-loop, 120 MT-CYB), not 300. These 40 labels remain untouched and
are assessed in callability, not counted as SNV false negatives. D08 and C10 are
excluded by their original flags. No NUMT/nuclear scenario enters the SNV universe.

The exhaustive SNV comparison space is independently audited against rCRS using
the original source span, strand and circular coordinate definitions: every existing
mitochondrial D/C fixture difference is a registered event, and stochastic errors
are disabled. Within that space, restrict to unambiguous input bases with Q≥20;
exclude registered non-primary events and truth-labelled non-callable positions.
An unexpected definitive substitution is FP; a wrong allele at an eligible positive
is both FP and FN. Calls outside the audited span are reported separately, not
declared false positives. Thus PPV/F1 describe this restricted, exhaustive synthetic
space, not all possible alignment artefacts or biological diagnostic accuracy.

Callability unit: the **820 explicitly position-defined truth rows**, with 720
expected callable and 100 expected non-callable labels. Sixty nuclear rows with
NA reference position are excluded. This includes NUMT-scenario mitochondrial and
chimeric-segment sentinels, reported separately from D-loop/MT-CYB. These are sparse
event/sentinel positions, not a genome-wide denominator. Observed reference,
variant or deletion status is callable; an absent/trimmed position is not callable.
All original callable labels are retained, including the C13 low-quality sentinels.

Identity unit: **all 800 reads**, exact classes from read_truth.tsv, without class
merging or dropping unaligned reads. Origin strata and the N03/N06 competitive/
chimeric stratum overlap; their denominators must not be added.

## Observation method

Current modified Mott trimming at the configured cutoff 0.02; minimap2 with the
production `-x sr -c --cs=short --secondary=yes -N 20` arguments against unchanged
rCRS and the existing full GRCh38.p14 nuclear-only index. Original production
alignment/identity summary expressions are selected by exact AST assignment names,
not copied classifier logic or executed operational scripts. Current
`alignment_to_observations()` uses Q20 and exact CIGAR/strand handling. Read-level
observations precede subject eligibility/reconciliation: this is component recovery,
not a claim about final subject-level retained-variant sensitivity. All 800 reads
remain accounted for even if Mott retains no sequence. No thresholds were fitted.

## Metric definitions

SNV: sensitivity = TP/(TP+FN); PPV = TP/(TP+FP); F1 =
2·PPV·sensitivity/(PPV+sensitivity), equivalently 2TP/(2TP+FP+FN)
when the component denominators exist. Zero precision and recall with nonzero
denominators yield F1=0. Undefined denominators yield NA, not zero.

Callability: accuracy=(TP+TN)/N; recall=TP/(TP+FN);
specificity=TN/(TN+FP); balanced accuracy=(recall+specificity)/2.
This is **synthetic callability recovery**, not biological sensitivity.

Identity: row-normalized confusion gives recall; column-normalized confusion gives
precision; per-class F1 uses the same formula. A class with absent expected or
predicted support has an undefined component/F1 and an explicit reason. Macro-F1
is the unweighted mean across expected classes only if every required F1 exists;
otherwise NA. A separate mean over defined classes is not labelled macro-F1.

## Aggregate and locus results

### SNV recovery

{md([x for x in s if x['scope']!='scenario'],['group','expected_positive','TP','FP','FN','sensitivity','PPV','F1','fp_evaluation_positions','outside_space_observed_snvs'])}
### Position-level callability

{md([x for x in c if x['scope']!='scenario'],['group','n_positions','TP_callable','TN_callable','FP_callable','FN_callable','accuracy','balanced_accuracy'])}
### Identity-screen classification

{md(identity,['stratum','n_reads','correct','accuracy','macro_F1','defined_F1_classes','expected_classes'])}
{md([x for x in classes if x['stratum']=='overall'],['identity_class','support','predicted','TP','recall','precision','F1','reason'])}
The full expected-by-observed matrix and scenario counts are supplied as TSVs.
Residual off-diagonal cells are disagreements with the locked expected classes,
not proof of biological origin or complete NUMT exclusion.

## Scenario detail and software checks

Every scenario appears in `synthetic_scenario_performance.tsv`; task-specific TSVs
also include scenario rows and their exact denominators. D05/D06 test poor-quality
edges; D08 borderline quality; C07 moderate quality; C10/C13 low quality;
D09/C11 ambiguity; D10–D12 circular origin. Read-length scenarios C06–C08 are
not silently made equivalent to full-target coverage.

{md(table(OUT/'synthetic_software_verification_summary.tsv'),['feature','n_tests','n_pass'])}
These deterministic software assertions verify existing functions and are not new
benchmark scenarios or an arbitrary combined performance score. In particular,
function-level circular handling can pass while an aligner clips an origin-adjacent
event; these are different checks. Multi-read function tests do not repair C13.

## Limitations

- D14/D15 fixture sequences are reference-identical: no actual insertion/deletion
  was introduced by the existing generator's substring assignment. Do not infer
  indel recovery from their callable sentinels or from generic software tests.
- C13's description promises one callable read, but both have low-quality profiles
  and both sentinel labels are TRUE. D08 FALSE labels differ from a simple Q20
  criterion. Callability disagreement includes these truth/design inconsistencies;
  it must not all be attributed to software defects.
- The sparse truth positions and repeated fixed sequence designs do not establish
  clinical generalization, independent biological validation or raw-trace accuracy.
- Identity expectations are evaluated against the current complete nuclear index,
  not used to construct alignment evidence or choose a reduced reference. No
  mismatch was removed by remapping classes or recalibrating the classifier.
- No heteroplasmy-screening performance is evaluated here. The locked frozen-v3
  rule set is unchanged and was not run.

## Reproducibility and interruption diagnostics

`synthetic_input_integrity.tsv` records identical before/after source hashes.
`synthetic_performance_manifest.tsv` locks aggregate/source/native inventories;
native synthetic evidence and process logs remain local in the ignored `native/`.
An initial Apptainer launch failed with exit 255 because sandbox socket operations
were prohibited, before any computational observations. Its log is retained; an
authorized environment retry uses identical scientific arguments. Stage markers
record completed output hashes so resumption does not silently replace evidence.
Each process is measured with `/usr/bin/time -v` and capped at 9 GiB address space.
Earlier session interruptions cannot be attributed to this failure without their
logs; previous unclean shutdown notices alone do not establish an OOM cause.

## Manuscript-facing results

For this **post-base-calling synthetic benchmark**, {s[0]['expected_positive']} SNVs
were analytically evaluable after the explicit pre-observation quality audit:
TP={s[0]['TP']}, FP={s[0]['FP']}, FN={s[0]['FN']}; sensitivity
{percent(s[0]['sensitivity'])}, PPV {percent(s[0]['PPV'])}, F1 {s[0]['F1']}.
The sparse callability evaluation covers {c[0]['n_positions']} truth positions:
agreement {percent(c[0]['accuracy'])}, balanced accuracy {percent(c[0]['balanced_accuracy'])}.
Identity classification covers {identity[0]['n_reads']} synthetic reads:
accuracy {percent(identity[0]['accuracy'])}, macro-F1 {identity[0]['macro_F1']}.
Undefined class metrics and material off-diagonal counts must accompany these
headlines; do not describe the entire benchmark as uniformly successful.
Detailed scenario results, origin strata, input-quality exclusions and software
verification belong in Supplementary material, with the truth inconsistencies
also disclosed in the main methodological limitations.

## Future Figure 4 data structure (no figure rendered)

At most three aggregate panels: A uses overall/locus rows from the SNV TSV with
TP/FP/FN, metric values and denominators; B uses the 2×2 overall callable counts;
C uses the complete overall multiclass confusion matrix, showing class support.
Keep zero/NA distinctions visible. Scenario-level metrics remain Supplementary.
"""
    (ROOT/"benchmark/reports/synthetic_level_a_performance_report.md").write_text(text)
    native=OUT/"native"
    write(native/"result_inventory.tsv",[
        dict(relative_path=str(p.relative_to(native)),size_bytes=p.stat().st_size,sha256=sha(p))
        for p in sorted(native.rglob("*")) if p.is_file() and p.name!="result_inventory.tsv"])
    paths=[p for p in OUT.iterdir() if p.is_file() and p.name!="synthetic_performance_manifest.tsv"]
    paths += [ROOT/p for p in ("benchmark/scripts/evaluate_synthetic_level_a.py",
        "benchmark/scripts/observe_synthetic_level_a.R","tests/test_synthetic_performance.py",
        "tests/test_synthetic_software_verification.R","benchmark/reports/synthetic_level_a_performance_report.md")]
    paths.append(native/"result_inventory.tsv")
    write(OUT/"synthetic_performance_manifest.tsv",[dict(artifact=str(p.relative_to(ROOT)),
        size_bytes=p.stat().st_size,sha256=sha(p),benchmark_scope=SCOPE) for p in sorted(paths)])

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--observe",action="store_true",help="fresh synthetic-only alignment/observation; refuses existing native evidence")
    parser.add_argument("--aggregate-only",action="store_true")
    parser.add_argument("--resume",action="store_true",help="resume interrupted observation stages with original input hashes; retain failure logs")
    parser.add_argument("--report-only",action="store_true")
    parser.add_argument("--score-mt",action="store_true",help="score SNV/callability from completed mt alignment only; never run an aligner")
    parser.add_argument("--report-mt",action="store_true",help="report only independently validated SNV/callability")
    args=parser.parse_args()
    assert sum((args.observe,args.aggregate_only,args.resume,args.report_only,args.score_mt,args.report_mt))==1
    if args.report_mt:
        report_mt(); return
    if args.score_mt:
        audit()
        native=OUT/"native"
        for row in table(OUT/"synthetic_input_integrity.tsv"):
            if row['path']!=NUCLEAR:
                assert sha(ROOT/row['path'])==row['sha256_before'],row['path']
        for name in ('prepare','mt'):
            for p,h in json.loads((native/(name+'.complete.json')).read_text()).items():
                assert sha(native/p)==h
        marker=native/'observe_mt.complete.json'
        if marker.exists():
            for p,h in json.loads(marker.read_text()).items(): assert sha(native/p)==h
        else:
            assert not (native/'positions.tsv').exists(), 'Uncertified existing observations'
            run(['apptainer','exec','mtdna-sanger.sif','Rscript',
                 'benchmark/scripts/observe_synthetic_level_a.R','observe_mt',str(native)],native/'observe_mt.log')
            marker.write_text(json.dumps({p:sha(native/p) for p in ('positions.tsv','alignment.tsv')},sort_keys=True)+'\n')
        s,c,_=aggregate(native,OUT,include_identity=False)
        print(json.dumps(dict(snv=s[0],callability=c[0],identity='PENDING_RESOURCE_DEPENDENT_EXECUTION'),indent=2))
        return
    if args.report_only:
        report(); return
    os.chdir(ROOT)
    a=audit()
    native=OUT/"native"
    if args.observe or args.resume:
        if args.resume:
            before=table(OUT/"synthetic_input_integrity.tsv")
            assert {r['path'] for r in before}==set(PROTECTED)
            for row in before:
                assert sha(ROOT/row['path'])==row['sha256_before']
        else:
            if native.exists() and any(native.iterdir()): raise RuntimeError("Existing native evidence must not be overwritten")
            native.mkdir(parents=True,exist_ok=True)
            before=[]
            for p in PROTECTED:
                print("HASH_START",p,flush=True)
                before.append(dict(path=p,sha256_before=sha(ROOT/p),size_bytes=(ROOT/p).stat().st_size))
                write(OUT/"synthetic_input_integrity.tsv",before)
                print("HASH_PASS",p,flush=True)
        write(OUT/"synthetic_input_integrity.tsv",before)
        audit_text=(f"# Evaluation universe — {SCOPE}\n\n"
          "Audit precedes observations. Existing 800 reads, 700 subjects, 35 scenarios, 880 truth rows; seed 20260809 and 20 replicates unchanged.\n\n"
          "SNV: 300 flag-qualified substitutions; 40 D05/D06 events have actual Q9–14 below current Q20 despite expected_callable=TRUE. Exclude these from the primary definitive-SNV denominator (260); retain their original labels in callability. D08/C10 remain excluded. No NUMT scenario contributes SNV positives or negatives.\n\n"
          "FP space: exhaustively audit every existing D/C mtDNA base against rCRS using source start/strand and circular coordinates; stochastic substitutions disabled and no unregistered sequence differences. Restrict to ACGT, raw Q>=20, source span; exclude registered non-primary events/non-callable labels. Wrong alleles at primary positive sites count FP and FN. Unmapped reads remain in the positive denominator. Report calls outside source space separately, not as negatives.\n\n"
          "Callability: all 820 truth rows with an explicit mt reference position, including NUMT-scenario mt/chimera sentinels; 60 nuclear rows have NA position and are excluded. Sparse events/sentinels, not every sequenced base. Current read-level reference/variant/deletion observations are callable. Missing or trimmed positions are not callable. No subject eligibility gate is added to this read-level component evaluation.\n\n"
          "Identity: all 800 reads; exact current production alignment-summary expressions and classifier against full existing nuclear primary-assembly index. No class collapse. Origin strata overlap the N03/N06 complex-scenario stratum and must not be added.\n\n"
          "Known fixture limitations: D14/D15 have unchanged reference sequence, so no indel-recovery claim. C13 both reads use low-quality profiles despite its description and TRUE sentinel labels. Borderline D08 FALSE labels may differ from current Q20 behavior. Do not repair these labels.\n")
        (OUT/"evaluation_universe.md").write_text(audit_text)
        prefix=["apptainer","exec","mtdna-sanger.sif"]
        def stage(name,command,output=None):
            marker=native/(name+".complete.json")
            if marker.exists():
                for p,h in json.loads(marker.read_text()).items(): assert sha(native/p)==h
                print("RESUME_VERIFIED",name,flush=True)
                return
            log=native/(name+".log")
            attempt=1
            while log.exists():
                log=native/(name+f".attempt{attempt}.log"); attempt+=1
            if output and output.exists():
                output.rename(native/(output.name+f".interrupted{attempt}"))
            run(command,log,output)
            files={"prepare":["trimmed.tsv","metrics.tsv","trimmed.fasta"],
                   "mt":["mt.paf"],"nuclear":["nuclear.paf"],
                   "observe":["identity.tsv","alignment.tsv","positions.tsv"]}[name]
            marker.write_text(json.dumps({p:sha(native/p) for p in files},sort_keys=True)+"\n")
        stage("prepare",prefix+["Rscript","benchmark/scripts/observe_synthetic_level_a.R","prepare",str(native)])
        options=["minimap2","-x","sr","-c","--cs=short","--secondary=yes","-N","20"]
        for ref,stem in ((REFERENCE,"mt"),(NUCLEAR,"nuclear")):
            stage(stem,prefix+options+[ref,str(native/"trimmed.fasta")],native/(stem+".paf"))
        stage("observe",prefix+["Rscript","benchmark/scripts/observe_synthetic_level_a.R","observe",str(native)])
        for row in before:
            row["sha256_after"]=sha(ROOT/row["path"])
            assert row["sha256_before"]==row["sha256_after"]
        write(OUT/"synthetic_input_integrity.tsv",before)
    results=aggregate(native,OUT)
    print(json.dumps(dict(snv=results[0][0],callability=results[1][0],identity=results[2][0]),indent=2))

if __name__ == "__main__": main()
