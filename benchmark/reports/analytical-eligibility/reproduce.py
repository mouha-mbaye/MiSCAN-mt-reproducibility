"""Post hoc decision comparison using the unchanged production R policy."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts/identity_numt_v2_evaluation'))
from analyze import (CLASSES, CONS, EVAL, PANELS, R, REF, digest, integrity, jsonl,
                     percent, resource_path, tsv, unique, workbook, write_tsv)
from resource_paths import resource_directory

STATUSES = ('eligible_mtDNA','excluded_nuclear_signal','excluded_complex_alignment',
            'excluded_low_mt_support','excluded_conflicting_reads','insufficient_information')
ELIGIBLE = STATUSES[0]
FAILED = 'decision_non_calculable'
NATIVE = EVAL/'native'
POLICY = Path('R/analytical_eligibility.R')
CONFIG = Path('config/analytical_eligibility.yml')
POINT = 'ADJUDICATED'
FAMILIES = {
    'A':'Même décision et même motif',
    'B':'Motif différent, appartenance inchangée',
    'C':'Inclusion indue par rapport à la politique de référence',
    'D':'Exclusion indue par rapport à la politique de référence',
    'E':'Conséquence indéterminée',
}


def prediction_inputs():
    refs = unique(jsonl(REF/'reference.jsonl'),'id')
    manifests = unique(jsonl(CONS/'manifest.jsonl'),'id')
    recipes = unique(jsonl(CONS/'recipes.jsonl'),'id')
    classified = unique(tsv(resource_path(EVAL/'identity_numt_v2_evaluation.tsv')),'id')
    ids = unique(tsv(resource_path(NATIVE/'classify/native/identity.tsv')),'candidate_subject_id')
    assert len(refs)==51 and all(d.keys()==refs.keys() for d in (manifests,recipes,classified,ids))
    assert Counter(r['status'] for r in refs.values()) == {POINT:46,'PARTIALLY_ADJUDICABLE':5}
    for id,r in refs.items():
        b,recipe,j,n=manifests[id],recipes[id],classified[id],ids[id]
        assert (r['panel'],r['lot'],r['block']) == (b['panel'],b['lot'],b['group']) == (recipe['panel'],recipe['lot'],recipe['group']) == (j['panel'],j['lot'],j['block'])
        assert r['L']==b['retained_length']==int(j['reference_length'])==int(n['trimmed_length'])
        assert r['origin']==b['origin']==j['origin_construction'] and n['locus']==j['locus']
        assert n['identity_class']==j['native_class'] in CLASSES and r['label']==(j['reference_class'] or None)
        assert r['admissible']==json.loads(j['admissible']) and r['status']==j['reference_status']
        assert n['filename']==id+'.ab1' and j['trimming_match']=='True'
    return refs,classified,recipes


def reference_candidates(refs, classified):
    wanted={p for row in refs.values() for field in ('mt_best','nuc_best') for p in row[field]}
    paths={}
    archived_nuc=defaultdict(list)
    with gzip.open(resource_path(REF/'verified_paths.jsonl.gz'),'rt') as stream:
        for line in stream:
            p=json.loads(line)
            if p['id'] in wanted:
                assert p['id'] not in paths
                paths[p['id']]=p
            if p['side']=='nuc':
                archived_nuc[p['q']].append((p['B'],p['I']))
    assert paths.keys()==wanted
    rows=[]
    for id,r in refs.items():
        candidate_sides=[]
        for side in ('mt','nuc'):
            ids=r[side+'_best']; state=r[side]
            if state=='QUALIFIED_SUPPORT':
                assert ids and all(paths[p]['q']==r['query'] and paths[p]['C1P'] and paths[p]['side']==side for p in ids)
                candidate_sides.append([paths[p] for p in ids])
            elif state in ('NEGATIVE_CERTIFIED_IN_DOMAIN','NEGATIVE_METHOD_BOUNDED','NOT_SEARCHED_BY_LENGTH'):
                assert not ids
                candidate_sides.append([None])
            else:
                raise ValueError(f'État de support incompatible avec la projection F01 {id} {side} {state}')
        classes=[r['label']] if r['label'] else r['admissible']
        assert classes and set(classes)<=set(CLASSES)
        for c,mt,nuc in product(classes,*candidate_sides):
            short=r['mt']=='NOT_SEARCHED_BY_LENGTH'
            assert short==(c=='too_short_to_interpret')
            row=dict(candidate=f'C{len(rows)+1:04d}',id=id,filename=id+'.ab1',locus=classified[id]['locus'],
                     trimmed_length=r['L'],structural_class=c,query_reference=r['query'],
                     complex_alignment='NA' if short else c=='complex_alignment',
                     mtdna_mapped='NA' if short else mt is not None,nuclear_mapped='NA' if short else nuc is not None,
                     mt_path=mt['id'] if mt else None,nuc_path=nuc['id'] if nuc else None,
                     mt_t0=mt['t0'] if mt else None,mt_tend=mt['tend_unrolled'] if mt else None,
                     mtdna_alignment_score=None,nuclear_alignment_score=None)
            for label,path in (('mtdna',mt),('nuclear',nuc)):
                for k,v in (('identity','I'),('query_coverage','C'),('aligned_query_bases','B')):
                    row[label+'_'+k]=path[v] if path else None
            for k,v in (('identity','I'),('query_coverage','C'),('aligned_query_bases','B')):
                row['delta_'+k]=mt[v]-nuc[v] if mt and nuc else None
            rows.append(row)
    return rows,archived_nuc


def r_decisions(candidates, rscript, work):
    path=work/'reference_inputs.tsv'
    # R's logical parser expects upper-case textual TRUE/FALSE.
    rows=[{k:str(v).upper() if isinstance(v,bool) else v for k,v in row.items()} for row in candidates]
    write_tsv(path,rows)
    subprocess.run([str(rscript),'--vanilla',str(HERE/'reproduce_policy.R'),str(resource_directory(NATIVE, 'trim/native/metrics.tsv')),str(path),str(work)],check=True)
    results=[tsv(work/name) for name in ('native_cutoff.tsv','native_summary.tsv','reference.tsv','parameters.tsv')]
    assert len(results[2])==len(candidates) and len({r['candidate'] for r in results[2]})==len(candidates)
    assert all(r['analytical_status'] in STATUSES for collection in results[:3] for r in collection)
    return results


def consequence(ref,ref_reason,native,native_reason):
    if native==FAILED: return 'E'
    if native==ELIGIBLE and ref!=ELIGIBLE: return 'C'
    if ref==ELIGIBLE and native!=ELIGIBLE: return 'D'
    return 'A' if (ref,ref_reason)==(native,native_reason) else 'B'


def order_status(values):
    return [s for s in STATUSES if s in values]


def combine(sources, r_out, archived_nuc):
    refs,classes,recipes=sources
    native,validation,candidates,parameters=r_out
    native=unique(native,'candidate_subject_id')
    validation=unique(validation,'candidate_subject_id')
    assert native.keys()<=refs.keys() and validation.keys()<=refs.keys()
    by=defaultdict(list)
    for candidate in candidates: by[candidate['id']].append(candidate)
    assert by.keys()==refs.keys()
    param={r['parameter']:r['value'] for r in parameters}
    ni,nb=float(param['nuclear.minimum_nuclear_identity']),int(param['nuclear.minimum_nuclear_aligned_bases'])
    cases=[]
    for id,r in refs.items():
        n=native.get(id,{})
        alt=validation.get(id,{})
        evidence=by[id]
        ref_options={(v['analytical_status'],v['analytical_reason']) for v in evidence}
        ds=order_status({x[0] for x in ref_options})
        predicted=n.get('analytical_status',FAILED)
        reason=n.get('analytical_reason')
        effects=sorted({consequence(d,z,predicted,reason) for d,z in ref_options})
        binary={s==ELIGIBLE for s in ds}
        eligible_state=('indéterminé' if predicted==FAILED or len(binary)!=1 else
                        ('accord' if (predicted==ELIGIBLE)==next(iter(binary)) else 'discordance'))
        if predicted==FAILED:
            explanation='Entrée requise indisponible pour le helper de production.'
        elif len(effects)>1:
            explanation='Les chemins et classes admissibles produisent plusieurs conséquences possibles.'
        elif effects==['A']:
            explanation='Statut et motif natif retrouvent la projection de référence.'
        elif effects==['B']:
            explanation='L’appartenance au jeu mt est inchangée. Le statut détaillé ou le motif R change.'
        else:
            explanation='Le seuil d’inclusion est franchi dans un seul parcours. Portée limitée à la politique de référence dérivée.'
        j=classes[id]
        row=dict(id=id,panneau=r['panel'],lot=r['lot'],bloc=r['block'],locus=j['locus'],provenance=r['origin'],
                 scenario_construction=j['scenario'],L=r['L'],reference_class_status=r['status'],reference_class=r['label'],
                 reference_classes_admissibles=r['admissible'],classe_native=j['native_class'],issue_classes=j['outcome'],
                 decision_reference=ds[0] if len(ds)==1 else None,decisions_reference_admissibles=ds,
                 motifs_reference=[f'{s} / {z}' for s,z in sorted(ref_options)],decision_native=predicted,motif_natif=reason,
                 provenance_decision_native='reproduite_depuis_PAF_et_metriques_geles' if predicted!=FAILED else FAILED,
                 decision_route_resume_QC=alt.get('analytical_status'),motif_route_resume_QC=alt.get('analytical_reason'),
                 statut_QC_concordant=predicted==alt.get('analytical_status'),
                 preuve_read_evidence_native=n.get('evidence_pattern'),
                 etat_decision_reference='unique' if len(ds)==1 else 'ensemble_admissible',
                 accord_statut=(predicted==ds[0]) if len(ds)==1 and predicted!=FAILED else None,
                 compatibilite_partielle=(predicted in ds) if r['status']!=POINT and predicted!=FAILED else None,
                 issue_eligibilite_binaire=eligible_state,consequence=effects[0] if len(effects)==1 else 'E',
                 consequences_admissibles=effects,justification=explanation,
                 cas_motif_meme_statut=(effects==['B'] and ds==[predicted]),
                 chemins_mt=r['mt_best'],chemins_nuc=r['nuc_best'],chemins_structure=r['structure_paths'],
                 preuve_reference=r['reason'],query_reference=r['query'],
                 chemins_nuc_archives_seuil_identite_et_bases=sum(B>=nb and I>=ni for B,I in archived_nuc[r['query']]),
                 origine_segments=[x['source'] for x in recipes[id]['segments']],
                 source_native='native/trim/native/metrics.tsv + native/{mt,nuclear}/native/{mt,nuclear}.paf',
                 source_reference='reference.jsonl + verified_paths.jsonl.gz')
        for k in ('mtdna_mapped','mtdna_identity','mtdna_aligned_query_bases','mtdna_query_coverage','nuclear_mapped',
                  'nuclear_identity','nuclear_aligned_query_bases','nuclear_query_coverage','delta_identity',
                  'delta_query_coverage','delta_aligned_query_bases','complex_alignment','target_bases_covered',
                  'number_mt_supported','number_nuclear_supported'):
            v=n.get(k,'NA')
            row['natif_'+k] = None if v=='NA' else v in ('TRUE',) if v in ('TRUE','FALSE') else float(v)
        cases.append(row)
    return cases


def summaries(cases):
    def score(rows):
        determ=[r for r in rows if r['decision_reference']]
        j=sum(r['accord_statut'] is True for r in determ)
        failures=sum(r['decision_native']==FAILED for r in rows)
        return dict(inscrits=len(rows),reference_unique=len(determ),reference_indeterminee=len(rows)-len(determ),
                    accords=j,discordances_statut=sum(r['accord_statut'] is False for r in determ),echecs=failures,
                    couverture=F(len(determ),len(rows)) if rows else None,
                    accord_statut=F(j,len(determ)) if determ else None,
                    eligibilite_binaire_indeterminee=sum(r['issue_eligibilite_binaire']=='indéterminé' for r in rows),
                    **{k:sum(r['consequence']==k for r in rows) for k in FAMILIES})
    core=[r for r in cases if (r['panneau'],r['lot'])==('COEUR','TEST')]
    by=defaultdict(list)
    for r in core: by[r['bloc']].append(r)
    assert len(core)==20 and len(by)==12
    blocks=[dict(bloc=b,**score(by[b])) for b in sorted(by)]
    active=sum(b['reference_unique']>0 for b in blocks)
    brute=Counter(); masse=defaultdict(F)
    for b in by.values():
        adjudicated=[r for r in b if r['decision_reference']]
        for r in adjudicated:
            k=r['decision_reference'],r['decision_native']
            brute[k]+=1
            masse[k]+=F(1,len(adjudicated)*active)
    primary=dict(panneau='Cœur test',**score(core),blocs=len(blocks),blocs_adjudicables=active,
                 couverture_bloc=sum(b['couverture'] for b in blocks)/len(blocks),
                 accord_bloc=sum(b['accord_statut'] for b in blocks if b['reference_unique'])/active)
    assert sum(brute.values())==primary['reference_unique'] and sum(masse.values())==1
    assert sum(masse[s,s] for s in STATUSES)==primary['accord_bloc']
    def matrix(values):
        return [{'reference':d,**{n:values.get((d,n),0) for n in (*STATUSES,FAILED)}} for d in STATUSES]
    panels=[]
    for (p,l),label in PANELS.items():
        entered=[r for r in cases if (r['panneau'],r['lot'])==(p,l)]
        panels.extend(dict(panneau=label,statut_classes=kind,**score([r for r in entered if r['reference_class_status']==kind]))
                      for kind in (POINT,'PARTIALLY_ADJUDICABLE') if any(r['reference_class_status']==kind for r in entered))
    overall=[dict(panneau='Ensemble descriptif',statut_classes=kind,**score([r for r in cases if r['reference_class_status']==kind]))
             for kind in (POINT,'PARTIALLY_ADJUDICABLE')]
    return primary,blocks,matrix(brute),matrix(masse),panels+overall


def rule_rows(parameters):
    rows=[dict(section='Paramètre chargé en R',entrée=p['parameter'],sortie=p['value'],source=str(CONFIG)) for p in parameters]
    for priority,condition,output in (
        (1,'Aucun read de L informatif','insufficient_information'),
        (2,'Plusieurs reads et preuves mt et nucléaire en conflit, option active','excluded_conflicting_reads'),
        (3,'Au moins un alignement complexe, option active','excluded_complex_alignment'),
        (4,'Au moins un support nucléaire selon les critères de présence et dominance','excluded_nuclear_signal'),
        (5,'Au moins un support mt satisfaisant les seuils du locus','eligible_mtDNA'),
        (6,'Un hit mt reste sous le seuil de support','excluded_low_mt_support'),
        (7,'Autres cas','insufficient_information'),
    ):
        rows.append(dict(section=f'Priorité {priority}',entrée=condition,sortie=output,source=f'{POLICY}:63–79'))
    for cls in CLASSES:
        possibilities={
            'too_short_to_interpret':'insufficient_information à L < 100',
            'complex_alignment':'excluded_complex_alignment à L ≥ 100 et indicateur complexe actif',
            'unmapped_both':'insufficient_information avec les deux indicateurs de hit faux',
            'mt_only_detected':'eligible_mtDNA si critères mt satisfaits, sinon excluded_low_mt_support',
            'nuclear_only_detected':'excluded_nuclear_signal si hit nucléaire crédible, sinon insufficient_information',
            'competitive_mt_nuclear':'eligible_mtDNA si critères mt satisfaits, sinon excluded_low_mt_support. Les marges de proximité Identity ne peuvent atteindre les marges nucléaires de la politique.',
        }.get(cls,'excluded_nuclear_signal si dominance nucléaire selon la politique, sinon eligible_mtDNA si support mt, sinon excluded_low_mt_support')
        rows.append(dict(section='Projection conditionnelle, un read et mêmes entrées',entrée=cls,
                         sortie=possibilities,source=f'R/numt_screen.R et {POLICY}'))
    for letter,text in FAMILIES.items():
        rows.append(dict(section='Conséquences',entrée=letter,sortie=text,source='F01 post hoc'))
    return rows


def markdown_table(headers, rows):
    return '\n'.join(['| '+' | '.join(headers)+' |', '| '+' | '.join(['---']*len(headers))+' |',
                     *['| '+' | '.join(map(str,row))+' |' for row in rows]])


def report(cases, primary, summaries_rows, receipt):
    points=[r for r in cases if r['reference_class_status']==POINT]
    discord=[r for r in points if r['issue_classes']=='discordance']
    partial=[r for r in cases if r['reference_class_status']!=POINT]
    assert len(points)==46 and len(discord)==18 and len(partial)==5
    assert Counter(r['consequence'] for r in discord)=={'A':4,'B':14}
    assert sum(r['accord_statut'] is True for r in points)==45
    assert all(r['consequence']=='A' for r in points if r['issue_classes']=='accord')
    assert all(r['compatibilite_partielle'] for r in partial)
    core=[r for r in discord if (r['panneau'],r['lot'])==('COEUR','TEST')]
    assert len(core)==7 and all(r['cas_motif_meme_statut'] and r['motif_natif']=='nuclear_only_high_confidence'
        and r['motifs_reference']==['excluded_nuclear_signal / nuclear_alignment_substantially_better'] for r in core)
    assert sum(len(r['decisions_reference_admissibles'])==1 for r in partial)==0
    assert all(r['statut_QC_concordant'] and r['motif_natif']==r['motif_route_resume_QC'] for r in cases)
    supporting=[r for r in discord if r['reference_class']=='mitochondrial_preferred' and r['classe_native']=='mt_only_detected']
    assert len(supporting)==4 and all(r['decision_reference']==r['decision_native']==ELIGIBLE
                                      and r['chemins_nuc_archives_seuil_identite_et_bases']==0 for r in supporting)
    partial_table=markdown_table(['Read','Statuts admissibles','Statut reproduit','Conséquence sur l’appartenance'],[
        (f'`{r["id"]}`', ', '.join(f'`{s}`' for s in r['decisions_reference_admissibles']), f'`{r["decision_native"]}`',
         'Indéterminée' if r['issue_eligibilite_binaire']=='indéterminé' else 'Non éligible dans les deux parcours') for r in partial])
    point_table=markdown_table(['Panneau','Statuts concordants / uniques','Inclusions indues','Exclusions indues','B · Motif changé'],[
        (x['panneau'],f'{x["accords"]}/{x["reference_unique"]}',x['C'],x['D'],x['B'])
        for x in summaries_rows if x['statut_classes']==POINT])
    mapping=markdown_table(['Classe Identity','Statut possible à entrées identiques, scénario `primary`, un read'],[
        (f'`{r["entrée"]}`',r['sortie']) for r in rule_rows([]) if r['section'].startswith('Projection')])
    return f'''# F01 — Impact décisionnel des discordances Identity/NUMT

**Les sept discordances du cœur test ne changent pas l’appartenance au jeu mitochondrial.** Les deux parcours excluent les 20 reads pour signal nucléaire, soit **20/20 accords de statut et 100 % à poids égal sur 12 blocs**. Pour les sept discordances de classe, le motif détaillé passe d’un avantage nucléaire sur un concurrent mitochondrial au motif nucléaire seul. L’accord de statut de 100 % coexiste avec un accord de classe de 65,0 % en reads et 66,7 % par bloc dans l’analyse gelée. Les deux mesures décrivent des sorties différentes de la même exécution. [Analyse multiclasses gelée](../identity_numt_v2_evaluation_01/IDENTITY_NUMT_V2_EVALUATION_01_REPORT.md)

## Politique effective

Le helper `evaluate_subject_eligibility()` travaille par sujet et locus à partir des preuves calculées par `evaluate_read_evidence()`. La classe Identity et le score AS ne pilotent aucune branche. Les scores servent à sélectionner ou à présenter les alignements en amont et les meilleurs reads dans la sortie. Le scénario `primary` s’applique ici aux fragments déjà gelés avec le trimming Mott à 0,02. La valeur historique `trimming.primary_cutoff: 0.05` du YAML d’éligibilité n’est pas utilisée par ces helpers pour retrimmer ou sélectionner le jeu de la variante. La qualité agit en amont par le trimming. Le seuil Phred 20 concerne l’appel de variants en aval. [Politique R](../../../R/analytical_eligibility.R#L37) · [Configuration d’éligibilité](../../../config/analytical_eligibility.yml#L32) · [Configuration des variants](../../../config/variant_calling.yml#L5)

- **Read informatif.** L ≥ 100 dans les deux loci. Un support mt requiert un hit, un locus cohérent, ≥ 100 bases query alignées et une identité/couverture d’au moins 0,95/0,50 en D-loop ou 0,97/0,40 en MT-CYB. Une cohérence de locus inconnue est tolérée par le helper. La route cutoff assimile cette cohérence à la présence d’un hit mt. La route générique joint le drapeau post-QC basé sur le chevauchement des intervalles des primaires et de la cible. Tous les hits mt de ce benchmark chevauchent la cible déclarée dans la route générique. [Route cutoff](../../../bin/define_analytical_set.R#L41) · [Drapeau post-QC](../../../bin/post_alignment_qc.R#L161) · [Couverture cible](../../../bin/summarize_alignment.R#L124)
- **Signal nucléaire.** Un hit crédible requiert L ≥ 100, ≥ 100 bases alignées et I ≥ 0,95. Il entraîne l’exclusion s’il n’y a pas de hit mt ou, en présence des deux hits, si le nucléaire dépasse le mt d’au moins 0,02 en identité **ou** 0,15 en couverture **ou** 100 bases alignées. L’évidence read `mt` applique en plus des marges mt de 0,01, 0,10 ou 50 bases face à un nucléaire crédible. La décision sujet-locus utilise `mt_supported`, et un filtre distinct en aval requiert une preuve read `mt` pour contribuer aux variants. [Helper](../../../R/analytical_eligibility.R#L44) · [Filtre de contribution](../../../bin/call_variants.R#L73)
- **Priorité et nomenclature.** Aucun read informatif → `insufficient_information`. Ensuite, dans l’ordre, conflit entre reads si l’option est active → `excluded_conflicting_reads`, complexité exclue dans le scénario → `excluded_complex_alignment`, signal nucléaire → `excluded_nuclear_signal`, support mt robuste → `eligible_mtDNA`, hit mt sous le seuil → `excluded_low_mt_support`, sinon `insufficient_information`. Le conflit nécessite plusieurs reads. Les 51 identifiants synthétiques désignent ici des unités sujet-locus à un read. [Helper](../../../R/analytical_eligibility.R#L63)

{mapping}

## Méthode post hoc

Le plan primaire, le gel de référence et le sceau des sorties Kaggle v2 ont été vérifiés en réutilisant la preuve existante pour l’index et les références volumineuses. Pour les 51 reads, le code exécute isolément les vraies fonctions de reconstruction des métriques cutoff et d’éligibilité sur les PAF et métriques gelés. Les décisions sont **reproduites** et les sorties officielles initiales portent sur l’identité. Les décisions obtenues à partir du résumé scellé complété avec le drapeau de locus post-QC concordent en statut et en motif pour 51/51 reads. [Résultats et traçabilité](DECISION_IMPACT_RESULTS.xlsx)

La référence décisionnelle est une **projection de la politique native sur la référence opérationnelle gelée**. La longueur indépendante retenue et le locus cible de construction sont communs aux deux parcours. Pour la référence, les meilleurs chemins C1-P gelés fournissent I=M/T, B et C=B/L, les deltas correspondants et le chevauchement du locus sur le rCRS, avec déroulement circulaire. Tous les ex æquo et toutes les classes admissibles sont propagés. La complexité suit la classe opérationnelle de chaque possibilité. La présence opérationnelle suit l’état de support C1-P. Les métriques d’alignement natives ne sont pas réutilisées côté référence. Cette convention distingue les supports C1-P des hits natifs, qui peuvent exister sans qualification C1-P, et borne la projection aux preuves archivées. La vérification avec la convention de locus cutoff donne les mêmes décisions sur ces chemins. Pour L < 100, la longueur suffit avant toute règle d’alignement. Cette référence dérivée partage la politique et des entrées avec la décision reproduite. Elle ne fournit ni vérité de provenance ni référence clinique. [Référence et plan gelés](../identity_numt_v2_reference_01/ANALYSIS_PLAN.md)

L’accord compare les six **statuts**. La catégorie A conserve le statut et le motif R. La catégorie B change le motif R ou le statut détaillé parmi des issues non éligibles. C et D désignent respectivement une inclusion et une exclusion indues relativement à cette projection. E conserve l’incertitude lorsque la conséquence diffère entre possibilités. Les accords et matrices portent sur les références décisionnelles uniques. Le poids de chaque bloc test adjudicable est égal et réparti entre ses reads décisionnellement adjudicables. Les échecs face à une décision unique comptent comme désaccords. Les ensembles de décisions et leur compatibilité restent visibles à part.

## Cœur test et panneaux secondaires

Pour le cœur test, couverture décisionnelle **20/20** et **12/12** blocs. La seule cellule non nulle des matrices brutes et pondérées est `excluded_nuclear_signal` → `excluded_nuclear_signal` (20 reads, masse 1). Il y a zéro inclusion indue, zéro exclusion indue, zéro changement de statut détaillé entre motifs d’exclusion, zéro échec et zéro décision indéterminée. Les sept changements de motif R sont `nuclear_alignment_substantially_better` → `nuclear_only_high_confidence`. Les 13 autres reads conservent classe, statut et motif. [Matrices et résultats par bloc](DECISION_IMPACT_RESULTS.xlsx)

{point_table}

Les 46 classes ponctuelles donnent chacune une décision unique et totalisent **45/46 accords de statut (97,8 %)**, avec **46/46 accords d’appartenance binaire**. Les 28 classes concordantes ont aussi un statut et un motif concordants. Sur les 18 discordances de classe, quatre sont A et 14 sont B. Parmi ces 14, 13 conservent le statut `excluded_nuclear_signal` mais changent de motif R lorsque le concurrent mt est absent du PAF. `D:N1` est le seul changement de statut détaillé. Le PAF fournit un hit nucléaire à 100 bases alignées, avec `nn:i:1` et 99 colonnes dans le dénominateur d’identité natif. La référence exige 100 paires ACGT et conduit à `insufficient_information`. Les deux parcours laissent le read hors du jeu mt. [Conséquences individuelles](DECISION_IMPACT_RESULTS.xlsx) · [Discordances et preuves PAF](../identity_numt_v2_evaluation_01/IDENTITY_NUMT_V2_DISCREPANCIES.xlsx)

**Supports nucléaires non détectés.** `MT:LINEAIRE250`, `M2:CYB100`, `M2:POLYC` et `D:Q_INTERNE` sont éligibles dans les deux parcours. Leurs meilleurs chemins nucléaires gelés sont C1-P, avec I ≈ 0,882, 0,940, 0,890 et 0,940, sous le seuil natif 0,95. Aucun chemin nucléaire archivé pour ces quatre reads ne satisfait conjointement I ≥ 0,95 et B ≥ 100. Le support mt franchit les seuils de son locus. La non-détection du concurrent nucléaire modifie la classe, sans inclusion indue établie par cette politique. `M2:CYB100` et `D:Q_INTERNE` partagent le même fragment retenu et le même chemin nucléaire de référence. [Chemins projetés et preuves](DECISION_IMPACT_RESULTS.xlsx)

## Références partielles

{partial_table}

Les cinq statuts reproduits appartiennent à leur ensemble dérivé. Aucune paire de classes admissibles ne se réduit à un seul **statut détaillé**. Trois ensembles se réduisent à une seule décision **binaire** non éligible. `D:CHIM_MT40` demeure incompatible en classification mais compatible en statut. Son motif nucléaire seul diffère des deux motifs dérivés. Pour `D:CHIMERE` et `D:CHIM_NUC_MT`, l’inclusion est possible d’après une explication admissible et indue d’après l’autre. Aucune inclusion certaine hors politique n’est donc établie, et la décision binaire reste indéterminée pour ces deux reads. Les deux unités reçoivent `eligible_mtDNA` avec une preuve read `uncertain` dans le helper utilisé ici. Le filtre de contribution en aval est distinct. Sur les 51 unités, 46 ont un statut de référence unique et 49 une appartenance binaire unique. Les 49 appartenances binaires déterminées concordent. [Références partielles et branches](DECISION_IMPACT_RESULTS.xlsx)

## Portée pour l’article et pour l’ablation

Dans ces 12 blocs nucléaires sélectionnés, les sept non-détections concurrentes mt masquent la préférence comparative mais préservent l’exclusion pour signal nucléaire. Le cœur ne contient aucun positif d’éligibilité. Les contrôles mt illustrent la différence entre homologie nucléaire C1-P et signal nucléaire suffisant au seuil d’éligibilité. Les chimères illustrent le caractère conditionnel des décisions lorsque la structure reste partielle, ainsi que la distinction entre éligibilité sujet-locus et contribution par read. Les résultats portent sur ce benchmark synthétique post-base-calling, ses deux loci et ses références fixes. Ils ne permettent pas d’estimer une sensibilité générale aux NUMTs, de conclure à une absence de support à partir d’un PAF vide, ni d’inférer une performance clinique ou un changement de variants finaux.

Pour l’ablation suivante, conserver séparément la classe Identity, le statut sujet-locus, le motif R et la preuve read `mt`. Mesurer les transitions d’appartenance par bloc et les changements de motif, en gardant le dénominateur gelé et les ensembles partiels. Suivre spécifiquement les pertes de concurrents mt, les quatre concurrents nucléaires sous le seuil, le cas ambigu `D:N1` et les chimères à statut conditionnel. Toute mesure de l’effet sur les variants exigera des sorties comparables au stade d’appel.

## Reproduction

```bash
python -B \\
  benchmark/reports/final_01_decision_impact/reproduce.py \\
  --output /tmp/final_01_decision_impact
```

[Table machine canonique](decision_impact.tsv) · [Manifeste Kaggle v{receipt['kernel_version']}](../identity_numt_v2_evaluation_01/KAGGLE_EXECUTION_MANIFEST.json)

**DECISION_IMPACT_COMPLETE**
'''


def discrepancy_mechanisms(cases):
    book=load_workbook(resource_path(EVAL/'IDENTITY_NUMT_V2_DISCREPANCIES.xlsx'),read_only=True,data_only=True)
    sheet=list(book['Dossiers'].values)
    book.close()
    indexed=unique([dict(zip(sheet[0],row)) for row in sheet[1:]],'id')
    for r in cases:
        d=indexed.get(r['id'])
        r['mecanisme_fonctionnel']=d['mecanisme'] if d else None
        r['preuve_discordance']=d['preuve'] if d else None
        if not d:
            continue
        if r['cas_motif_meme_statut']:
            r['justification']+=' Le hit nucléaire garde les seuils. Le PAF mt est vide, alors que les chemins gelés justifient une comparaison bilatérale.'
        elif r['id']=='D:N1':
            r['justification']+=' Le N exclut la qualification C1-P malgré la présence du hit natif.'
        elif r['consequence']=='A' and r['classe_native']=='mt_only_detected':
            r['justification']+=' Les chemins nucléaires archivés restent sous les critères nucléaires de la politique.'


def build(output,rscript):
    receipt,seal=integrity()
    sources=prediction_inputs()
    candidates,archived_nuc=reference_candidates(*sources[:2])
    with TemporaryDirectory(prefix='idv2-f01-policy-') as t:
        r_out=r_decisions(candidates,rscript,Path(t))
    cases=combine(sources,r_out,archived_nuc)
    discrepancy_mechanisms(cases)
    primary,blocks,brute,weighted,summary=summaries(cases)
    core=[r for r in cases if (r['panneau'],r['lot'])==('COEUR','TEST')]
    assert len(core)==20 and all(r['decision_native']==r['decision_reference']=='excluded_nuclear_signal' for r in core)
    evidence_paths=(POLICY,CONFIG,Path('R/alignment.R'),Path('R/numt_screen.R'),Path('bin/summarize_alignment.R'),
                    Path('bin/define_analytical_set.R'),Path('bin/call_variants.R'),
                    Path('config/variant_calling.yml'),Path('assets/regions/mtDNA_targets.tsv'),
                    EVAL/'identity_numt_v2_evaluation.tsv',EVAL/'IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx',
                    EVAL/'IDENTITY_NUMT_V2_DISCREPANCIES.xlsx',EVAL/'native/execution_manifest.json',
                    REF/'reference.jsonl',REF/'verified_paths.jsonl.gz',REF/'freeze_manifest.json',REF/'ANALYSIS_PLAN.md',
                    CONS/'manifest.jsonl',CONS/'recipes.jsonl',HERE/'reproduce.py',HERE/'reproduce_policy.R')
    trace=[dict(element=str(p),valeur=digest(p),type='SHA256') for p in evidence_paths]
    trace.extend(dict(element=k,valeur=v,type='métadonnée') for k,v in {
        'Kernel':receipt['kernel'],'Kernel version':receipt['kernel_version'],'Sceau UTC':seal['sealed_at_utc'],
        'Archive native SHA256':receipt['native_archive_sha256'],'R':str(rscript),
        'Portée':'51 unités synthétiques sujet-locus à un read. Décisions natives reproduites, scénario primary à c=0.02.',
        'Identifiants':'Par ID unique. Classe native scellée. Statuts natifs reconstruits selon la route cutoff effective.',
        'Référence':'I=M/T, B et C=B/L sur meilleurs C1-P gelés et ex æquo. Union des résultats pour toutes les classes admissibles.',
        'Dépendance':'Même politique et même locus cible. Longueurs vérifiées égales entre les parcours. Aucune mesure native d’alignement injectée dans la référence.',
        'Matrices':'Statuts de référence uniques seuls. Masse égale par bloc adjudicable, divisée entre ses reads adjudicables.',
        'Catégorie B':'Différencier changement du statut détaillé et changement du motif du helper à statut identique.',
        'Branches de référence':len(candidates),
    }.items())
    partial=[r for r in cases if r['reference_class_status']!=POINT]
    consequences=[r for r in cases if r['issue_classes']!='accord' or r['consequence']!='A']
    # The reference and native decision worksheets retain the exact helper inputs and outcomes.
    def typed(rows):
        def convert(v):
            if v in ('NA',''): return None
            if v in ('TRUE','FALSE'): return v=='TRUE'
            try: return float(v)
            except ValueError: return v
        return [{k:convert(v) for k,v in r.items()} for r in rows]
    output.mkdir(parents=True,exist_ok=True)
    names=('DECISION_IMPACT_REPORT.md','DECISION_IMPACT_RESULTS.xlsx','decision_impact.tsv')
    if any((output/n).exists() for n in names):
        raise FileExistsError('Choisir un répertoire sans livrable F01 existant')
    with TemporaryDirectory(dir=output,prefix='.f01-') as temp:
        work=Path(temp)
        (work/names[0]).write_text(report(cases,primary,summary,receipt))
        workbook(work/names[1],{
            'Règle de décision':rule_rows(r_out[3]),'Cœur test':[primary],'Reads':cases,'Blocs test':blocks,
            'Matrice brute':brute,'Matrice pondérée':weighted,'Panneaux':summary,'Références partielles':partial,
            'Conséquences':consequences,'Branches de référence':typed(r_out[2]),
            'Preuves natives cutoff':typed(r_out[0]),'Preuves résumé et QC':typed(r_out[1]),'Traçabilité':trace,
        })
        write_tsv(work/names[2],cases)
        assert len(tsv(work/names[2]))==51
        for name in names:
            os.link(work/name,output/name)
    print('DECISION_IMPACT_COMPLETE')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--rscript',type=Path,default=R)
    args=parser.parse_args()
    build(args.output,args.rscript)
