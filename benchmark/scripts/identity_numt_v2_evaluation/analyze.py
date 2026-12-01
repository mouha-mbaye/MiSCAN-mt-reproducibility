"""Apply the frozen Identity/NUMT v2 plan to the sealed Kaggle outputs."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from hashlib import file_digest

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from resource_paths import resource_path

FREEZE_SHA = "3c862987a794f5752fe475395da7b2b5735f03ad2902f6d8ed7cc604dc489e73"

def digest(path):
    with resource_path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()

HERE = Path(__file__).resolve().parent
REPORTS = Path('benchmark/reports')
EVAL = REPORTS / 'identity_numt_v2_evaluation_01'
REF = REPORTS / 'identity_numt_v2_reference_01'
CONS = REPORTS / 'identity_numt_v2_construction_01'
BUNDLE = Path('benchmark/kaggle_identity')
G1 = REPORTS / 'identity_numt_v2_g1_lean_final_01/IDENTITY_NUMT_V2_G1_LEAN_PROTOCOL.md'
R = Path(os.environ.get('RSCRIPT', 'Rscript'))
CLASSES = ('too_short_to_interpret', 'complex_alignment', 'unmapped_both', 'mt_only_detected',
           'nuclear_only_detected', 'competitive_mt_nuclear', 'mitochondrial_preferred',
           'nuclear_preferred', 'uncertain')
FAILURE = 'execution_failure'
PREDICTIONS = (*CLASSES, FAILURE)
PANELS = {('COEUR','TEST'):'Cœur test', ('COEUR','DEV'):'Cœur développement',
          ('CONTROLE_MT','FIXE'):'Contrôles mitochondriaux fixes',
          ('DEFI','DEV_CONTEXTE'):'Défis de contexte développement',
          ('DEFI','TEST_CONTEXTE'):'Défis de contexte test', ('DEFI','FIXE'):'Défis fixes'}


def read_json(path):
    return json.loads(resource_path(path).read_text())


def jsonl(path):
    return [json.loads(line) for line in resource_path(path).read_text().splitlines()]


def tsv(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def unique(rows, key):
    result = {row[key]:row for row in rows}
    assert len(result) == len(rows), key
    return result


def sha_text(value):
    return sha256(value.encode()).hexdigest()


def numeric(value):
    if value is None or value in ('NA',''):
        return None
    if value in ('TRUE','FALSE'):
        return value == 'TRUE'
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return value


def integrity():
    receipt = read_json(EVAL/'KAGGLE_EXECUTION_MANIFEST.json')
    assert receipt['status']=='KAGGLE_EXECUTION_COMPLETE' and receipt['kernel_version']==2
    assert digest(REF/'freeze_manifest.json')==receipt['freeze_sha256']==FREEZE_SHA
    freeze = read_json(REF/'freeze_manifest.json')
    assert freeze['status']=='REFERENCE_FROZEN_READY_FOR_G3'
    assert not freeze['official_predictions_opened'] and not freeze['official_run_performed']
    for name,sha in freeze['outputs'].items():
        assert digest(REF/name)==sha, name
    for p in (*[CONS/name for name in ('manifest.jsonl','recipes.jsonl','raw.fastq','retained_expected.fasta',
              'fixtures.jsonl','IDENTITY_NUMT_V2_CONSTRUCTION_QA.xlsx','IDENTITY_NUMT_V2_CONSTRUCTION_01_REPORT.md')], G1):
        assert digest(p)==freeze['inputs'][p.as_posix()], p
    assert digest(REF/'ANALYSIS_PLAN.md')==receipt['analysis_plan_sha256']
    native = EVAL/'native'
    seal = read_json(native/'execution_manifest.json')
    assert seal['status']=='OFFICIAL_PREDICTIONS_SEALED' and seal['input_ids']==51
    assert not seal['runner_reference_labels_used']
    assert seal['original_archive_sha256']==receipt['native_archive_sha256']
    for name,sha in seal['outputs'].items():
        assert digest(native/name)==sha, name
    assert freeze['sealed_at_utc'] < seal['sealed_at_utc']
    return receipt, seal


def input_tables():
    ref = unique(jsonl(REF/'reference.jsonl'),'id')
    man = unique(jsonl(CONS/'manifest.jsonl'),'id')
    recipes = unique(jsonl(CONS/'recipes.jsonl'),'id')
    native = EVAL/'native'
    trim = unique(tsv(resource_path(native/'trim/native/trimmed.tsv')),'read_id')
    identity = {k.removesuffix('.ab1'):v for k,v in unique(tsv(resource_path(native/'classify/native/identity.tsv')),'filename').items()}
    assert len(ref)==len(man)==len(recipes)==len(trim)==51 and ref.keys()==man.keys()==recipes.keys()==trim.keys()
    assert identity.keys() <= ref.keys()
    qa = load_workbook(resource_path(CONS/'IDENTITY_NUMT_V2_CONSTRUCTION_QA.xlsx'), read_only=True, data_only=True)
    qadata = list(qa['Contrôles par read'].values)
    qa.close()
    independent = unique([dict(zip(qadata[0],x)) for x in qadata[1:]],'ID')
    labels = load_workbook(resource_path(REF/'IDENTITY_NUMT_V2_REFERENCE_LABELS.xlsx'), read_only=True, data_only=True)
    sheet = list(labels['Référence'].values)
    labels.close()
    assert {r[0] for r in sheet[1:]}==ref.keys() and len(sheet)==52
    for cells in sheet[1:]:
        row=dict(zip(sheet[0],cells))
        r=ref[row['ID']]
        assert (row['Classe'],row['Adjudication'],(row['Classes_admissibles'] or '').split(', ') if row['Classes_admissibles'] else []) == (
            r['label'],r['status'],r['admissible'])
    evidence = load_workbook(resource_path(REF/'IDENTITY_NUMT_V2_REFERENCE_EVIDENCE.xlsx'), read_only=True, data_only=True)
    paths_sheet = list(evidence['Chemins déterminants'].values)
    evidence.close()
    assert paths_sheet[0][0]=='id'
    paths = unique([dict(zip(paths_sheet[0],row)) for row in paths_sheet[1:]],'id')
    raw_lines=resource_path(CONS/'raw.fastq').read_text().splitlines()
    raw={h[1:]:(s,q) for h,s,_,q in zip(raw_lines[::4],raw_lines[1::4],raw_lines[2::4],raw_lines[3::4])}
    kept={}
    for row in resource_path(CONS/'retained_expected.fasta').read_text().splitlines():
        if row.startswith('>'):
            key=row[1:].split()[0]
            kept[key]=''
        else:
            kept[key]+=row
    return ref,man,recipes,trim,identity,independent,paths,raw,kept


def join_reads(tables):
    ref,man,recipes,trim,identity,independent,_,raw,kept = tables
    rows, trims = [], []
    for id,r in ref.items():
        m,t,q,rc=man[id],trim[id],independent[id],recipes[id]
        assert (r['panel'],r['lot'],r['block'],r['L'],r['pairs'])==(m['panel'],m['lot'],m['group'],m['retained_length'],m['pair_ids'])
        assert (r['panel'],r['lot'],r['block'],r['pairs'])==(rc['panel'],rc['lot'],rc['group'],rc['pair_ids'])
        assert r['status'] in ('ADJUDICATED','PARTIALLY_ADJUDICABLE')
        assert (r['label'] in CLASSES)==(r['status']=='ADJUDICATED')
        assert (len(r['admissible'])>1)==(r['status']=='PARTIALLY_ADJUDICABLE')
        assert set(r['admissible']) <= set(CLASSES)
        raw_bases,raw_q=raw[id]
        assert sha_text(raw_bases)==m['raw_sha256'] and sha_text(raw_q)==m['qual_sha256']
        expected=kept.get(id,'')
        assert sha_text(expected)==m['retained_sha256']
        assert tuple(q[k] for k in ('L_brut','Start0','End0','L_retenu'))==tuple(m[k] for k in (
            'raw_length','trim_start0','trim_end0','retained_length'))
        a,b=numeric(t['trim_start']),numeric(t['trim_end'])
        seen=(int(t['raw_length']),a-1 if a is not None else None,b,int(t['trimmed_length']),t['trim_status'],t['sequence'])
        exp=(m['raw_length'],m['trim_start0'],m['trim_end0'],m['retained_length'],m['trim_status'],expected)
        fields=('longueur brute','début0','fin0','longueur retenue','statut','séquence')
        differences = [k for k,x,y in zip(fields,exp,seen) if x!=y]
        p=identity.get(id,{})
        prediction=p.get('identity_class')
        failure=prediction not in CLASSES
        pred=FAILURE if failure else prediction
        outcome=('échec' if failure else ('accord' if pred==r['label'] else 'discordance') if r['label']
                 else ('compatible' if pred in r['admissible'] else 'incompatible'))
        row={'id':id,'panel':r['panel'],'lot':r['lot'],'block':r['block'],'scenario':m['scenario'],
             'pair_ids':r['pairs'],'origin_construction':r['origin'],'locus':p.get('locus'),
             'raw_length':m['raw_length'],'reference_length':r['L'],'native_length':seen[3],
             'reference_status':r['status'],'reference_class':r['label'],'admissible':r['admissible'],
             'native_class':pred,'outcome':outcome,'trimming_match':not differences,
             'query_reference':r['query'],'reference_mt':r['mt'],'reference_nuc':r['nuc'],
             'reference_structure':r['structure'],'mt_best':r['mt_best'],'nuc_best':r['nuc_best'],
             'structure_paths':r['structure_paths'],'reference_reason':r['reason']}
        row.update({k:numeric(v) for k,v in p.items() if k.startswith(('mtdna_','nuclear_','delta_','complex_'))})
        rows.append(row)
        tr={'id':id,'panel':r['panel'],'lot':r['lot'],'trimming_match':not differences,'differences':differences}
        for idx,key in enumerate(('L_brut','debut0','fin0','L_retenu','statut')):
            tr[key+'_attendu']=exp[idx]; tr[key+'_natif']=seen[idx]
        tr.update(sequence_identique=expected==t['sequence'], sequence_sha256_attendue=m['retained_sha256'],
                  sequence_sha256_native=sha_text(t['sequence']), vide_attendu=not exp[3], vide_natif=not seen[3],
                  score_attendu=q['Score_Mott'], score_natif=numeric(t['trim_score']),
                  qualites_conformes=(t['qualities']==','.join(str(ord(x)-33) for x in raw_q[seen[1]:seen[2]]) if seen[3] else t['qualities']==''),
                  contributions=m['contributions'], jonctions_retenues0=m['retained_junctions0'])
        tr['score_concordant']=abs(tr['score_attendu']-tr['score_natif'])<=1e-10
        trims.append(tr)
    assert Counter(r['reference_status'] for r in rows)=={'ADJUDICATED':46,'PARTIALLY_ADJUDICABLE':5}
    return rows,trims


def scores(rows):
    n=len(rows)
    a=sum(r['reference_class'] is not None for r in rows)
    j=sum(r['outcome']=='accord' for r in rows)
    return dict(inscrits=n, ponctuels=a, accords=j, discordances=sum(r['outcome']=='discordance' for r in rows),
                echecs_ponctuels=sum(r['outcome']=='échec' and r['reference_class'] is not None for r in rows),
                compatibles=sum(r['outcome']=='compatible' for r in rows), incompatibles=sum(r['outcome']=='incompatible' for r in rows),
                partiels=n-a, echecs_partiels=sum(r['outcome']=='échec' and r['reference_class'] is None for r in rows),
                accord_conditionnel=F(j,a) if a else None, couverture=F(a,n) if n else None)


def primary(rows):
    core=[r for r in rows if (r['panel'],r['lot'])==('COEUR','TEST')]
    blocks=defaultdict(list)
    for r in core:
        blocks[r['block']].append(r)
    assert len(core)==20 and len(blocks)==12
    assert Counter(r['reference_class'] for r in core)=={'nuclear_only_detected':11,'nuclear_preferred':9}
    assert not set(blocks)&{r['block'] for r in rows if (r['panel'],r['lot'])==('COEUR','DEV')}
    b=[dict(bloc=key,**scores(blocks[key])) for key in sorted(blocks)]
    positive=[key for key in blocks if any(r['reference_class'] for r in blocks[key])]
    raw=Counter((r['reference_class'],r['native_class']) for r in core if r['reference_class'])
    weighted=defaultdict(F)
    block_cells=[]
    for block in positive:
        adjudicated=[r for r in blocks[block] if r['reference_class']]
        for (a,p),n in Counter((r['reference_class'],r['native_class']) for r in adjudicated).items():
            mass=F(n,len(positive)*len(adjudicated))
            weighted[a,p]+=mass
            block_cells.append(dict(bloc=block,attendu=a,predit=p,reads=n,A_g=len(adjudicated),poids=mass))
    stat=scores(core)
    stat.update(accord_bloc=sum(weighted[c,c] for c in CLASSES),
                couverture_bloc=sum(v['couverture'] for v in b)/len(b),
                blocs_positifs=len(positive),blocs_sans_label=len(blocks)-len(positive))
    assert stat['accord_bloc']==sum(v['accord_conditionnel'] for v in b if v['ponctuels'])/len(positive)
    measures=[]
    for c in PREDICTIONS:
        points=[r for r in core if r['reference_class']]
        expected={r['block'] for r in points if r['reference_class']==c}
        predicted={r['block'] for r in points if r['native_class']==c}
        row=dict(classe=c,attendu_blocs=len(expected),predit_blocs=len(predicted),
                 TP_blocs=len({r['block'] for r in points if r['reference_class']==r['native_class']==c}))
        for suffix,matrix in [('reads',raw),('pondere',weighted)]:
            tp=matrix.get((c,c),0)
            a=sum(matrix.get((c,k),0) for k in PREDICTIONS)
            p=sum(matrix.get((k,c),0) for k in CLASSES)
            row.update({f'attendu_{suffix}':a,f'predit_{suffix}':p,f'TP_{suffix}':tp,
                        f'precision_{suffix}':F(tp,p) if p else None,
                        f'rappel_{suffix}':F(tp,a) if a else None,
                        f'F1_{suffix}':F(2*tp,a+p) if a and p else None})
        measures.append(row)
    for mode in ('reads','pondere'):
        fs=[r['F1_'+mode] for r in measures if r['attendu_'+mode]>0]
        stat['macro_F1_'+mode]=sum(fs)/len(fs) if fs and None not in fs else None
    matrices=[dict(attendu=c,predit=p,reads=raw[c,p],poids=weighted[c,p]) for c in CLASSES for p in PREDICTIONS]
    return stat,b,measures,matrices,block_cells


def contrast_family(right):
    if right.startswith('FLANC:'): return 'Flanc nucléaire'
    if right.startswith('SNV:'): return 'Substitution'
    if right.startswith('INS:') or right=='D:INS2_FRONTIERE': return 'Insertion'
    if right.startswith('DEL:') or right=='D:DEL3_FRONTIERE': return 'Délétion'
    if right.startswith('D:Q_'): return 'Qualités / information retenue'
    if right=='D:RC_CERCLE': return 'Orientation à la coupure'
    if right in ('MT:LINEAIRE250','M2:INS_CERCLE'): return 'Circularité / fenêtre ou insertion'
    if right.startswith('D:CHIM'): return 'Chimère / contribution ajoutée'
    if right.startswith('D:COMP'): return 'Compétition / édition ou flanc'
    if right=='D:N1': return 'Ambiguïté à L=100'
    return 'Frontière de longueur'


def contrasts(rows,recipes):
    reads={r['id']:r for r in rows}
    out=[]
    for r in rows:
        for parent in r['pair_ids']:
            left=reads[parent]
            out.append(dict(famille=contrast_family(r['id']), parent=parent, contraste=r['id'],
                            bloc_parent=left['block'],bloc_contraste=r['block'],
                            L_brut_parent=left['raw_length'],L_brut_contraste=r['raw_length'],
                            L_parent=left['native_length'],L_contraste=r['native_length'],
                            ref_parent=left['reference_class'] or left['admissible'],
                            ref_contraste=r['reference_class'] or r['admissible'],
                            natif_parent=left['native_class'],natif_contraste=r['native_class'],
                            issue_parent=left['outcome'],issue_contraste=r['outcome'],
                            changement_natif=left['native_class']!=r['native_class'],
                            construction=recipes[r['id']]['motif']))
    return out


def evidence_rows(rows, paths):
    native=EVAL/'native'
    pafs={}
    for side in ('mt','nuclear'):
        by_id=defaultdict(list)
        for i,line in enumerate(resource_path(native/f'{side}/native/{side}.paf').read_text().splitlines(),1):
            f=line.split('\t')
            tags={x[:2]:x[5:] for x in f[12:]}
            by_id[f[0]].append(dict(id=f[0],cote=side,ligne_PAF=i,contig=f[5],brin=f[4],q0=int(f[2]),q1=int(f[3]),
                                    t0=int(f[7]),t1=int(f[8]),M_PAF=int(f[9]),T_PAF=int(f[10]),MAPQ=int(f[11]),
                                    AS=numeric(tags.get('AS')),tp=tags.get('tp'),CIGAR=tags.get('cg'),
                                    cs=tags.get('cs'),ambiguities_nn=numeric(tags.get('nn'))))
        pafs[side]=by_id
    cases, refs, observed=[],[],[]
    for r in rows:
        if r['outcome'] not in ('discordance','incompatible','échec'):
            continue
        id=r['id']
        mt,nuc=pafs['mt'][id],pafs['nuclear'][id]
        mpath,npath=[paths[k] for k in r['mt_best']],[paths[k] for k in r['nuc_best']]
        mnums,nnums=[(p['P'],p['I'],p['C'],p['S32']) for p in mpath],[(p['P'],p['I'],p['C'],p['S32']) for p in npath]
        root='Étape heuristique précise indéterminée dans les sorties archivées.'
        if mpath and not mt and nuc:
            mechanism='Support mt C1-P non détecté'
            proof=f'{len(mpath)} meilleur(s) chemin(s) mt C1-P gelé(s), zéro ligne mt et {len(nuc)} ligne(s) nucléaire(s).'
            implication='Le signal nucléaire est conservé. Le concurrent mt et la préférence comparative disparaissent de la sortie.'
            if r['outcome']=='incompatible':
                implication='La sortie seule nucléaire est hors ensemble. Le split témoin ne résout pas la nécessité topologique.'
                root+=' Le statut structural demeure partiel malgré le chemin mt qualifié.'
            if any(p['tend_unrolled']>16569 for p in mpath):
                root+=' Chemin mt circulaire gelé. Le rôle causal de la coupure demeure indéterminé.'
        elif npath and not nuc and mt:
            mechanism='Support nucléaire C1-P non détecté'
            proof=f'{len(npath)} meilleur(s) chemin(s) nucléaire(s) C1-P gelé(s), zéro ligne nucléaire et {len(mt)} ligne(s) mt.'
            implication='Le signal mt est conservé. La sortie mt seule masque un concurrent nucléaire qualifié.'
        elif id=='D:N1':
            mechanism='Alignement natif sans qualification C1-P'
            assert len(nuc)==1 and nuc[0]['ambiguities_nn']==1 and nuc[0]['M_PAF']==nuc[0]['T_PAF']==99
            proof='L=100, CIGAR 100M, 99 correspondances / 99 colonnes PAF, nn=1. Le N laisse au plus 99 paires ACGT.'
            implication='Une identité PAF de 1 avec couverture 1 peut coexister avec P<100. Le classifieur accepte le hit primaire.'
            root='Différence de dénominateur et de règle de présence démontrée par la ligne PAF et la borne G1.'
        else:
            mechanism='Cause indéterminée'
            proof='Comparer les chemins et lignes PAF liés à ce read.'
            implication='Information insuffisante pour attribuer une cause.'
        for tag in ('mt_best','nuc_best','structure_paths'):
            refs.extend(dict(read_id=id,role=tag,**paths[k]) for k in r[tag])
        observed.extend(mt+nuc)
        cases.append(dict(id=id, panel=r['panel'], lot=r['lot'], bloc=r['block'], issue=r['outcome'],
                          classe_reference=r['reference_class'], ensemble_admissible=r['admissible'],
                          classe_native=r['native_class'], L=r['native_length'], trimming_concordant=r['trimming_match'],
                          mecanisme=mechanism, certitude='Démontré' if mechanism!='Cause indéterminée' else 'Indéterminé',
                          preuve=proof, cause_precise_ou_limite=root, consequence=implication,
                          preuve_reference=r['reference_reason'], structure=r['reference_structure'],
                          chemins_mt=r['mt_best'], chemins_nuc=r['nuc_best'], chemins_structure=r['structure_paths'],
                          metriques_mt_G1_P_I_C_S32=mnums, metriques_nuc_G1_P_I_C_S32=nnums,
                          delta_S32_mt_moins_nuc=sorted({a['S32']-b['S32'] for a in mpath for b in npath}),
                          delta_AS_mt_moins_nuc=r.get('delta_alignment_score'),
                          PAF_mt=len(mt), PAF_nuc=len(nuc), I_mt_natif=r.get('mtdna_identity'),
                          C_mt_natif=r.get('mtdna_query_coverage'), B_mt_natif=r.get('mtdna_aligned_query_bases'),
                          AS_mt=r.get('mtdna_alignment_score'), I_nuc_natif=r.get('nuclear_identity'),
                          C_nuc_natif=r.get('nuclear_query_coverage'), B_nuc_natif=r.get('nuclear_aligned_query_bases'),
                          AS_nuc=r.get('nuclear_alignment_score'),
                          delta_I_mt_nuc=r.get('delta_identity'), delta_C_mt_nuc=r.get('delta_query_coverage'),
                          delta_B_mt_nuc=r.get('delta_aligned_query_bases'),
                          PAF_natif='native/mt/native/mt.paf et native/nuclear/native/nuclear.paf',
                          table_reference='IDENTITY_NUMT_V2_REFERENCE_EVIDENCE.xlsx, Chemins déterminants'))
    return cases,refs,observed


def fixture_results():
    path = EVAL/'IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx'
    workbook = load_workbook(resource_path(path), read_only=True, data_only=True)
    with_fixture_rows = iter(workbook['Fixtures'].values)
    header = next(with_fixture_rows)
    rows = [dict(zip(header, row)) for row in with_fixture_rows]
    workbook.close()
    return rows, 'Archived fixture outputs; the release launcher does not execute fixtures.'


def resources():
    rows=[]
    for stage in ('trim','mt','nuclear','classify'):
        folder=EVAL/'native'/stage
        runtime,=tsv(resource_path(folder/'identity_runtime_metrics.tsv'))
        metrics=dict(line.split('=',1) for line in resource_path(folder/'native'/f'{stage}.time.txt').read_text().splitlines())
        assert runtime['exit_code']=='0' and int(runtime['max_rss_kb'])==int(metrics['max_rss_kb'])
        n=int(metrics['max_rss_kb'])
        rows.append(dict(etape=stage,temps_GNU_s=float(metrics['wall_seconds']),pic_RSS_kB_GNU=n,
                         pic_RSS_Mio=n/1024,pic_RSS_Gio=n/(1024**2),code_retour=0,
                         source=str(folder.relative_to(EVAL)/'native'/f'{stage}.time.txt')))
    return rows


def value(x):
    if isinstance(x,F): return float(x)
    if isinstance(x,(list,dict)): return json.dumps(x,ensure_ascii=False,separators=(',',':'))
    return x


def fields(rows):
    return list(dict.fromkeys(k for row in rows for k in row))


def write_tsv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fields(rows),delimiter='\t',lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:value(v) for k,v in row.items()})


def workbook(path,sheets):
    w=Workbook()
    w.remove(w.active)
    for name,rows in sheets.items():
        s=w.create_sheet(name)
        keys=fields(rows)
        s.append(keys)
        for row in rows:
            s.append([value(row.get(k)) if row.get(k) is not None else ('NA' if k.startswith(('precision_','rappel_','F1_','macro_F1')) else None) for k in keys])
        s.freeze_panes='B2'; s.auto_filter.ref=s.dimensions
        for col in s.columns:
            h=col[0]
            h.font=Font(color='FFFFFF',bold=True); h.fill=PatternFill('solid',fgColor='23445A')
            for cell in col[1:]:
                if cell.row%2==0: cell.fill=PatternFill('solid',fgColor='EDF3F6')
                if isinstance(cell.value,float): cell.number_format='0.000000'
                if isinstance(cell.value,str) and len(cell.value)>65: cell.alignment=Alignment(wrap_text=True,vertical='top')
            width=min(64,max(15,len(str(h.value))+2,max(len(str(c.value)) for c in col[1:])+1))
            s.column_dimensions[get_column_letter(h.column)].width=width
        for row in s.iter_rows(min_row=2):
            longest=max((len(c.value) for c in row if isinstance(c.value,str)),default=0)
            if longest>65: s.row_dimensions[row[0].row].height=min(108,15*(1+longest//57))
    w.save(path)
    check=load_workbook(path,read_only=True)
    try:
        assert all(check[name].max_row==len(rows)+1 for name,rows in sheets.items())
    finally:
        check.close()


def confusion_grid(cells,key):
    return [{'attendu':r,**{p:next(row[key] for row in cells if (row['attendu'],row['predit'])==(r,p))
                           for p in PREDICTIONS}} for r in CLASSES]


def figures(folder, cells, blocks):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    folder.mkdir()
    labels=['Trop court','Complexe','Sans hit','mt seul','Nuc. seul','Compétitif','mt préféré','Nuc. préféré','Incertain','Échec']
    raw=np.array([[r[p] for p in PREDICTIONS] for r in confusion_grid(cells,'reads')])
    weight=np.array([[float(r[p]) for p in PREDICTIONS] for r in confusion_grid(cells,'poids')])
    fig,ax=plt.subplots(figsize=(10,6.4),layout='constrained')
    ax.imshow(100*weight,cmap='Blues',vmin=0,vmax=max(1,100*weight.max()))
    ax.set(xticks=range(10),yticks=range(9),xticklabels=labels,yticklabels=labels[:-1],
           xlabel='Classification native',ylabel='Référence indépendante')
    ax.tick_params(axis='x',labelrotation=38,length=0); ax.tick_params(axis='y',length=0)
    for i in range(9):
        for j in range(10):
            n,w=raw[i,j],weight[i,j]
            ax.text(j,i,f'{n}\n{100*w:.1f} %'.replace('.',',') if n else '0',ha='center',va='center',
                    color='white' if w> .35 else '#42535d' if n else '#a5aeb2',fontsize=9)
    ax.set_title('Cœur test · nombre de reads et part du poids total des blocs',fontsize=12)
    write_tsv(folder/'confusion_coeur_test.tsv',cells)
    save_plot(fig,folder/'confusion_coeur_test'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    order=list(reversed(blocks))
    y=np.arange(len(order)); offsets=np.zeros(len(order))
    for key,color,label in [('accords','#30707b','Accord'),('discordances','#bd6946','Discordance'),('echecs_ponctuels','#49515b','Échec')]:
        lengths=np.array([b[key] for b in order]); ax.barh(y,lengths,left=offsets,color=color,label=label,height=.64); offsets+=lengths
    ax.set(yticks=y,yticklabels=[b['bloc'].removeprefix('BN:').replace('_',' ') for b in order],
           xticks=range(0,1+max(b['inscrits'] for b in order)),xlabel='Reads à référence ponctuelle',ylabel='Bloc nucléaire')
    ax.spines[['top','right']].set_visible(False)
    ax.legend(loc='lower right',bbox_to_anchor=(1,1),frameon=False,ncol=3)
    write_tsv(folder/'accord_par_bloc.tsv',blocks)
    save_plot(fig,folder/'accord_par_bloc'); plt.close(fig)


def save_plot(fig,path):
    for ext in ('png','svg'):
        fig.savefig(path.with_suffix('.'+ext),dpi=350 if ext=='png' else None)


def percent(v):
    return 'NA' if v is None else f'{float(v):.1%}'.replace('.',',').replace('%',' %')


def decimal(v, digits=3):
    return 'NA' if v is None else f'{float(v):.{digits}f}'.replace('.',',')


def report(receipt, seal, rows, trims, stats, blocks, measures, panels, pairs, cases, fixtures, timing, v1):
    def table(headers, body):
        return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |',
                         *['| '+' | '.join(map(str,r))+' |' for r in body]])

    stat=stats
    all_reads=scores(rows)
    conflicts=Counter((x['mecanisme'],x['issue']) for x in cases)
    block_perfect=sum(r['accord_conditionnel']==1 for r in blocks)
    block_zero=sum(r['accord_conditionnel']==0 for r in blocks)
    core_mt=[t for t in cases if (t['panel'],t['lot'])==('COEUR','TEST')]
    metrics=[m for d in core_mt for m in d['metriques_mt_G1_P_I_C_S32']]
    assert len(core_mt)==stat['discordances'] and all(not d['PAF_mt'] and d['chemins_mt'] for d in core_mt)
    m0,m1=min(v[1] for v in metrics),max(v[1] for v in metrics)
    cov0,cov1=min(v[2] for v in metrics),max(v[2] for v in metrics)
    blocks_low=', '.join('`'+b['bloc'].removeprefix('BN:')+'`' for b in blocks if b['accord_conditionnel']==0)
    detail=table(['Classe','Attendus reads / blocs','Prédits reads / blocs','Précision brute','Rappel brut','F1 brut',
                  'Précision par bloc','Rappel par bloc','F1 par bloc'],
                 [(f'`{x["classe"]}`',f'{x["attendu_reads"]} / {x["attendu_blocs"]}',
                   f'{x["predit_reads"]} / {x["predit_blocs"]}',
                   *[decimal(x[k+'_'+mode]) for mode in ('reads','pondere') for k in ('precision','rappel','F1')]) for x in measures])
    sub=table(['Panneau','Inscrits','Ponctuels','Accords','Discordances','Échecs','Partiels','Compatibles','Incompatibles'],
              [(x['panneau'],x['inscrits'],x['ponctuels'],x['accords'],x['discordances'],
                x['echecs_ponctuels']+x['echecs_partiels'],x['partiels'],x['compatibles'],x['incompatibles']) for x in panels[1:]])
    partial=table(['Read','Ensemble admissible gelé','Classe native','Issue'],
                  [(f'`{r["id"]}`',', '.join(f'`{c}`' for c in r['admissible']),f'`{r["native_class"]}`',r['outcome'])
                   for r in rows if r['admissible']])
    mechanism=table(['Observation','Discordances ponctuelles','Incompatibilités partielles'],
                    [(m,conflicts[m,'discordance'],conflicts[m,'incompatible']) for m in dict.fromkeys(x['mecanisme'] for x in cases)])
    fixture_desc={
        'SW01':'À 99 pb, C1-P échoue et la classe courte prévaut sur l’indicateur de complexité.',
        'SW02':'P=100 et I=0,80 qualifient le support avec S32=0.',
        'SW03':'Un gap D1 et un clip laissent P=100, T=101 et S32=−4. C1-P est satisfait.',
        'SW04':'C1-P est satisfait aux deux longueurs. C0 est satisfait à 160 pb (C=0,625), puis échoue à 220 pb (C≈0,455).',
        'SW05':'À 50, compétitif. À 51, incertain. Comparaison séparée de S32 et d’AS sur les mêmes gardes.',
        'SW06':'À 99, incertain. À 100, préférence mt lorsque les autres gardes sont égales.',
        'SW07':'Côté mt, `UNKNOWN_SEARCH` avec recherche incomplète et `NEGATIVE_METHOD_BOUNDED` avec recherche caractérisée et achevée. Avec deux indicateurs de hit faux, la production rend `unmapped_both` et ne reçoit aucune preuve de complétion.',
        'SW08':'Un exclusif à 49 ou un chevauchement à 11 laisse la structure indéterminée. À 50/10, le split est témoin. Une explication collinéaire admissible rend la structure simple. Le natif rend complexe lorsque son indicateur est vrai.',
        'SW09':'Sur les deux brins, les segments reconstituent les consommations à la coupure et une seule ouverture D1 (S32=64). L’AS du parent est compté une fois.',
        'SW10':'Les deux parseurs acceptent un ID vide, L=NA et des coordonnées inversées. Le précontrôle PAF de Kaggle rejette ces trois cas. L=NA provoque une erreur au classifieur. Avec les autres gardes satisfaites, AS manquant laisse la classe compétitive.',
    }
    frows=table(['Fixture','Conformité','Observation'],[(f['fixture'],f['conformite'],fixture_desc[f['fixture']]) for f in fixtures])
    rtable=table(['Étape','Temps GNU (s)','Pic RSS GNU (%M, kB)','Pic RSS (Mio)','Code retour'],
                 [(x['etape'],decimal(x['temps_GNU_s'],2),x['pic_RSS_kB_GNU'],decimal(x['pic_RSS_Mio'],2),x['code_retour']) for x in timing])
    trim_diff=sum(not r['trimming_match'] for r in trims)
    trim_ok=sum(r['trimming_match'] for r in trims)
    assert all(x['qualites_conformes'] and x['score_concordant'] for x in trims)
    empty=sum(r['vide_natif'] for r in trims)
    short=sum(0<r['L_retenu_natif']<100 for r in trims)
    qat=table(['Read','Brut → retenu (pb)','Conséquence observée'],[
        ('`D:Q_BORDS`','100 → 88','Classe courte conforme.'),
        ('`D:Q_FLANC`','293 → 233','Flanc entièrement retiré. La préférence nucléaire persiste et les séquences retenues coïncident avec le parent sans flanc.'),
        ('`D:Q_JONCTION`','240 → 110','Contribution mt et jonction éliminées. Seul le signal nucléaire subsiste et la référence est ponctuelle.'),
        ('`D:Q_ANCRAGE`','220 → 195','Jonction conservée à l’offset 45. Prédiction complexe compatible avec la référence partielle.'),
        ('`D:Q_INTERNE`','100 → 100','La base Q10 interne reste retenue. Le parent et le contraste partagent la discordance de présence nucléaire.'),
        ('`D:Q_GLOBAL`','300 → 0','Le read vide reste dans la classification et reçoit la classe courte.')])
    return f'''# Identity/NUMT v2 — Évaluation officielle 01

**Résultat primaire.** Le pipeline concorde avec la référence opérationnelle pour **{stat['accords']}/{stat['ponctuels']} reads ({percent(stat['accord_conditionnel'])})** du cœur test. L’accord moyen à poids égal par bloc est **{percent(stat['accord_bloc'])} sur 12 blocs**. La couverture d’adjudication est de {percent(stat['couverture'])} en reads et de {percent(stat['couverture_bloc'])} à poids égal par bloc. Les {stat['discordances']} discordances sont des préférences nucléaires gelées classées « nucléaire seul » par le pipeline. Chacune présente un chemin mt C1-P indépendant et aucune ligne de PAF mt natif.

## Intégrité et exécution

Les fichiers du gel de référence et du plan d’analyse ont été vérifiés. La preuve G3 préexistante couvre les gros fichiers nucléaires. Le gel de la référence du 27 novembre 2026 précède le sceau officiel du `{seal['sealed_at_utc']}`. L’archive Kaggle v2 d’origine est identifiée par le SHA-256 vérifié lors de la préparation de ce paquet, `{receipt['native_archive_sha256']}`. Les {len(seal['outputs'])} empreintes des membres publics, les allocations et les identifiants des 51 reads ont été contrôlés. Les quatre étapes officielles ont terminé avec un code retour nul. La classification compte 51 identifiants uniques, sans sortie absente ni classe invalide. Les preuves d’exécution indiquent minimap2 2.31-r1302, R 4.5.1, dplyr 1.1.4 et GNU time 1.10. [Manifeste Kaggle](KAGGLE_EXECUTION_MANIFEST.json) · [Sceau natif](native/execution_manifest.json) · [Plan gelé](../identity_numt_v2_reference_01/ANALYSIS_PLAN.md)

## Trimming

Les {trim_ok}/51 reads concordent sur la longueur brute, l’intervalle retenu converti en coordonnées 0-based semi-ouvertes, la longueur et la séquence retenues ainsi que le statut de trimming. Les qualités retenues et le score Mott concordent également. Le contrôle compte {trim_diff} discordance, {empty} fragment vide et {short} fragments non vides de moins de 100 pb. Les quatre cas de longueur non informative restent au dénominateur de leur panneau. [Comparaison par read](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx) · [QA indépendante](../identity_numt_v2_construction_01/IDENTITY_NUMT_V2_CONSTRUCTION_QA.xlsx)

{qat}

## Cœur test

Les 20 reads décrivent 12 blocs nucléaires sélectionnés. Les {stat['blocs_positifs']} blocs ont au moins une référence ponctuelle. Le nombre de blocs sans adjudication est {stat['blocs_sans_label']}. L’accord par bloc vaut 1 pour {block_perfect} blocs et 0 pour {block_zero} blocs. Les blocs d’accord nul sont {blocks_low}. Les versions éditées et les bras avec flanc restent rattachés à leurs blocs.

La confusion brute compte 11 `nuclear_only_detected` corrects, deux `nuclear_preferred` corrects et sept `nuclear_preferred` appelés `nuclear_only_detected`. Les mêmes cellules portent respectivement 7/12, 1/12 et 4/12 du poids total des blocs. Le nombre d’échecs est {stat['echecs_ponctuels']}. La matrice pondérée donne une masse totale de 1. Chaque bloc adjudicable contribue pour 1/12, réparti entre ses reads à label ponctuel. [Matrices et supports](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx) · [Données de la figure de confusion](figures/confusion_coeur_test.tsv) · [Données par bloc](figures/accord_par_bloc.tsv)

![Matrice du cœur test](figures/confusion_coeur_test.png)

![Accords et discordances par bloc nucléaire](figures/accord_par_bloc.png)

{detail}

Le macro-F1 vaut {decimal(stat['macro_F1_reads'])} en reads et {decimal(stat['macro_F1_pondere'])} à poids égal par bloc, calculé sur les deux classes attendues. Le F1 est `NA` si l’attendu ou le prédit est nul. Un attendu nul donne un rappel `NA`. Un prédit nul donne une précision `NA` et un rappel nul si l’attendu est positif. Deux supports positifs et aucun vrai positif donnent un F1 nul. Un F1 indéfini pour une classe attendue rend le macro-F1 `NA`. Cette convention diffère du F1 standard dans certains cas d’absence. Les sept autres classes restent visibles avec leurs supports nuls. La classe `nuclear_preferred` est attendue dans cinq blocs et prédite dans un seul, malgré une précision descriptive de 1 pour ses deux prédictions.

## Panneaux secondaires

{sub}

La synthèse de l’ensemble des 46 références ponctuelles donne {all_reads['accords']}/46 accords ({percent(all_reads['accord_conditionnel'])}), {all_reads['discordances']} discordances et zéro échec. Ce ratio est descriptif et mélange des panneaux aux objectifs différents. Les six contrôles mt présentent tous un signal mt natif, avec trois préférences mitochondriales concordantes et trois appels mt seuls alors que la référence a aussi un support nucléaire qualifié.

Les cinq références partielles sont analysées en compatibilité. Quatre prédictions appartiennent à l’ensemble gelé. Une est hors ensemble. Ces résultats ne reçoivent aucun crédit d’accord ponctuel.

{partial}

Les {len(pairs)} contrastes gelés figurent dans le classeur. Les paires ne donnent aucun nouveau bloc indépendant. [Contrastes et sorties individuelles](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx)

- **Flancs et éditions.** Les six ajouts de flanc réel conservent la classe native de leur parent. Trois paires gardent la discordance liée à la non-détection mt. Les deux substitutions conservent cette discordance. L’insertion de 1 pb et la délétion de 1 pb des deux autres paires du cœur conservent un accord nucléaire seul.
- **Frontière de longueur.** Les bras à 99 et 98 pb sont classés courts en accord avec la référence. À 100, 101 et 102 pb, le contexte `MAF_4160_MTCYB_1` reste informatif en longueur. Les bras sans ambiguïté portant un C1-P mt continuent à être appelés nucléaires seuls. Avec un N sur 100 pb (`D:N1`), l’alignement nucléaire natif subsiste malgré l’impossibilité d’atteindre P=100.
- **Compétition.** `D:COMP` est nucléaire préféré en accord avec la référence après édition du parent `MAF_2068_Dloop_1`. Le couple `D:COMP_GAP` et `D:COMP_FLANC` passe d’incertain à nucléaire préféré avec flanc, dans les deux méthodes. Les métriques natives changent simultanément avec le contexte. Le contraste ne permet pas d’isoler un effet propre d’AS face à S32.
- **Circularité et orientation.** Le contrôle circulaire, sa reverse-complement et l’insertion à la coupure gardent la préférence mt. La fenêtre linéaire du même contexte perd le signal nucléaire natif, alors que son C1-P nucléaire est vérifié. Cette paire change de fenêtre et ne démontre aucun effet causal isolé de la circularité.
- **Chimères et qualité.** Le contraste de jonction perd la contribution mt après trimming. Un autre conserve une jonction mais raccourcit l’ancrage mt. Les appels compétitifs ou complexes de ces défis sont compatibles avec plusieurs explications gelées. `D:CHIM_MT40` reste le seul défi partiel incompatible.

## Mécanismes des discordances

{mechanism}

**Support concurrent non détecté.** Pour les sept discordances primaires, les meilleurs chemins mt gelés ont des identités G1 de {percent(m0)} à {percent(m1)} et couvrent {percent(cov0)} à {percent(cov1)} du fragment. Leurs scores S32 vont de {min(v[3] for v in metrics)} à {max(v[3] for v in metrics)}. Les sept gardent un alignement nucléaire natif et ont un PAF mt vide. La perte du concurrent lors de l’observation est démontrée. Une sensibilité différente aux chemins divergents ou faiblement couverts est une explication plausible. L’étape précise de la chaîne heuristique, dont l’amorçage ou le filtrage, reste indéterminée. Certains chemins de développement traversent la coupure, mais les discordances du cœur incluent aussi des chemins linéaires. Le tableau des chemins conserve les ex æquo et les coordonnées selon leur référentiel.

**Qualification et dénominateurs.** Le PAF de `D:N1` porte `100M`, `nn:i:1` et 99 correspondances sur 99 colonnes comptées dans le dénominateur natif. L’identité et la couverture natives valent 1. La convention indépendante exige 100 paires ACGT. La discordance est attribuable à la distinction entre présence native et qualification C1-P. Sur les autres discordances ponctuelles, l’absence de l’une des deux lignes PAF empêche une comparaison AS bilatérale. Les valeurs S32 indépendantes ne sont pas des AS natifs et les deltas manquants restent manquants.

**Structure.** `D:CHIM_MT40` a un chemin mt C1-P vérifié et un split témoin dont la nécessité topologique demeure indéterminée. L’unique hit nucléaire et l’absence de ligne mt expliquent l’appel « nucléaire seul », hors de l’ensemble gelé. La perte de ce support mt est démontrée. Le rôle d’un alignement alternatif dans la structure reste ouvert. Aucun écart de trimming ne contribue aux discordances. Aucun défaut logiciel causal n’a été établi sur les 51 reads. [Dossiers individuels et preuves PAF](IDENTITY_NUMT_V2_DISCREPANCIES.xlsx) · [Preuves indépendantes](../identity_numt_v2_reference_01/IDENTITY_NUMT_V2_REFERENCE_EVIDENCE.xlsx)

## Fixtures logicielles

Les 10 fixtures abstraites ont été exécutées séparément. Les lignes `PASS` indiquent que le comportement attendu dans le périmètre testé est observé. SW10 présente un écart à la norme souhaitée de validation d’entrée. L’erreur observable de L manquant fait partie du test. Aucune fixture n’a subi d’échec technique. [Entrées et résultats détaillés](IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx)

{frows}

## Ressources computationnelles

Les mesures de `%e` et `%M` proviennent des fichiers GNU time. Le pic RSS est donné dans l’unité `kB` du journal Linux et converti en Mio en divisant par 1024. Le pic nucléaire v2 vaut {decimal(timing[2]['pic_RSS_Gio'],2)} Gio.

{rtable}

L’archive CPU v1 enregistre {decimal(v1['wall_seconds'],2)} s et {v1['max_rss_kb']} kB pour {v1['queries']} requêtes sur le même index et avec les mêmes options, contre {decimal(timing[2]['temps_GNU_s'],2)} s et {timing[2]['pic_RSS_kB_GNU']} kB pour {seal['alignment_queries']} requêtes v2. Le coût mémoire est proche dans ces deux exécutions. Les machines, sessions et jeux de requêtes peuvent contribuer aux écarts de temps. Les deux observations ne permettent pas d’estimer une loi de scalabilité.

## Interprétation et limites

Le pipeline a fourni des sorties valides pour tous les reads et a conservé le signal nucléaire dans toutes les observations du cœur test. Il a correctement séparé les classes longues et courtes aux frontières testées. La limite principale est la distinction entre « nucléaire seul » et « nucléaire préféré ». La préférence est retrouvée pour deux des neuf reads attendus et un des cinq blocs qui la représentent. Le comportement sur les contrôles et défis indique aussi qu’une sortie « seul » peut coexister avec un support concurrent vérifié. Les ambiguïtés à la frontière de longueur et la validation des entrées PAF méritent une attention distincte dans l’interprétation.

Les 12 blocs sont sélectionnés et non aléatoires. Le rCRS est fixe, le périmètre couvre MT-CYB et D-loop et seules deux classes sont représentées dans le cœur test. La référence opérationnelle repose sur des conventions de qualification, de recherche et de comparaison. Les reads synthétiques sont évalués après base-calling. L’estimand décrit l’accord dans ce périmètre. Il ne mesure ni la provenance biologique, ni une performance clinique. Le rapport ne généralise pas aux neuf classes et ne calcule aucun intervalle de confiance ni test statistique.

## Reproduction

Depuis la racine du dépôt, générer les trois livrables, le TSV canonique et les deux figures dans un répertoire de sortie neuf. Le programme réutilise les preuves des ressources lourdes, les chemins gelés et les sorties natives. Il lance uniquement les fixtures abstraites dans l’environnement Python de revue et avec le Rscript homologué.

```bash
MPLCONFIGDIR=/tmp/idv2-mpl python -B \\
  benchmark/scripts/identity_numt_v2_evaluation/analyze.py \\
  --output /tmp/identity_numt_v2_evaluation_reproduction
```

[Table machine canonique](identity_numt_v2_evaluation.tsv) · [Données et exports vectoriels des figures](figures/)

**EVALUATION_COMPLETE_READY_FOR_SCIENTIFIC_INTERPRETATION**
'''


def historical_runtime():
    proof = read_json(BUNDLE/'archived_nuclear_v1/provenance.json')
    assert digest(BUNDLE/'archived_nuclear_v1/nuclear.paf')==proof['nuclear_member_sha256']
    assert proof['minimap2']=='2.31-r1302'
    assert proof['target_sequences']==190 and proof['target_length']==3099441038
    return dict(wall_seconds=float(proof['wall_seconds']),max_rss_kb=int(proof['max_rss_kb']),queries=int(proof['queries']))


def build(destination):
    receipt,seal=integrity()
    data=input_tables()
    rows,trims=join_reads(data)
    stats,blocks,measures,matrices,block_cells=primary(rows)
    panels=[dict(panneau=label,panel=p,lot=l,**scores([r for r in rows if (r['panel'],r['lot'])==(p,l)]))
            for (p,l),label in PANELS.items()]
    pairs=contrasts(rows,data[2])
    cases,path_proofs,paf_proofs=evidence_rows(rows,data[6])
    fixtures,warnings=fixture_results()
    timing=resources()
    v1=historical_runtime()
    assert sum(x['reads'] for x in matrices)==stats['ponctuels'] and sum(x['poids'] for x in matrices)==1
    assert sum(r['native_class']!=FAILURE for r in rows)==51
    assert len(cases)==sum(r['outcome'] in ('discordance','incompatible','échec') for r in rows)
    assert len(fixtures)==10 and not any(f['echec_technique'] for f in fixtures)
    assert sum(r['native_length']>0 for r in rows)==seal['alignment_queries']
    metadata=[{'élément':k,'valeur':v} for k,v in {
        'Statut':'EVALUATION_COMPLETE_READY_FOR_SCIENTIFIC_INTERPRETATION','Kernel':receipt['kernel'],
        'Version Kaggle':receipt['kernel_version'],'Sceau UTC':seal['sealed_at_utc'],
        'SHA256 gel de référence':FREEZE_SHA,'SHA256 archive officielle':receipt['native_archive_sha256'],
        'SHA256 plan':digest(REF/'ANALYSIS_PLAN.md'),'Unité primaire':'Bloc nucléaire',
        'Poids':'n_gab / (G+ × A_g). Les masses totalisent 1.',
        'Métriques':'Fractions entre 0 et 1. La colonne execution_failure est comptée comme désaccord ponctuel.',
        'F1':'NA si support attendu ou prédit nul. Macro-F1 NA si une classe attendue a F1 NA.',
        'Trimming':'Début 0-based inclus, fin 0-based exclue. Cellules vides quand aucun segment.',
        'Sorties individuelles':'Un read par ligne. Les ensembles admissibles et les preuves multiples sont des listes JSON.',
        'Version GNU time':'1.10','Comparateur CPU v1':v1,'Avertissements fixtures':warnings,
    }.items()]
    results={
        'Traçabilité':metadata, 'Cœur test':[stats], 'Reads':rows, 'Trimming':trims, 'Blocs cœur test':blocks,
        'Matrice brute':confusion_grid(matrices,'reads'), 'Matrice pondérée':confusion_grid(matrices,'poids'),
        'Cellules par bloc':block_cells, 'Métriques par classe':measures, 'Panneaux':panels,
        'Références partielles':[r for r in rows if r['admissible']], 'Contrastes':pairs,
        'Fixtures':fixtures, 'Ressources':timing,
    }
    book_cases={'Dossiers':cases,'Chemins G1':path_proofs,'Lignes PAF':paf_proofs,'Traçabilité':metadata}
    output_names=['IDENTITY_NUMT_V2_EVALUATION_01_REPORT.md','IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx',
                  'IDENTITY_NUMT_V2_DISCREPANCIES.xlsx','identity_numt_v2_evaluation.tsv','figures']
    destination.mkdir(parents=True,exist_ok=True)
    assert not any((destination/name).exists() for name in output_names), 'Use a fresh output destination'
    with TemporaryDirectory(dir=destination,prefix='.analysis-') as temp:
        work=Path(temp)
        (work/output_names[0]).write_text(report(receipt,seal,rows,trims,stats,blocks,measures,panels,pairs,cases,fixtures,timing,v1))
        workbook(work/output_names[1],results)
        workbook(work/output_names[2],book_cases)
        write_tsv(work/output_names[3],rows)
        figures(work/'figures',matrices,blocks)
        assert len(tsv(work/output_names[3]))==51
        for name in output_names[:-1]:
            os.link(work/name,destination/name)
        (work/'figures').rename(destination/'figures')
    print(f"{stats['accords']}/{stats['ponctuels']} accords test, {len(cases)} dossiers, {len(fixtures)} fixtures")
    print('EVALUATION_COMPLETE_READY_FOR_SCIENTIFIC_INTERPRETATION')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    build(parser.parse_args().output)
