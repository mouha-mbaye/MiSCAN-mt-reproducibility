"""Reproduce the five F03 endpoints from sealed inputs and the F02 contract."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile

from openpyxl import load_workbook

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[2]
sys.path.insert(0,str(BENCH/'scripts/identity_numt_v2_evaluation'))
from analyze import digest, integrity, jsonl, resource_path, unique, tsv, workbook, write_tsv, PANELS, REF

DESIGN = Path('benchmark/reports/final_02_ablation_design')
DESIGN_INPUTS = ('ABLATION_DESIGN.xlsx', 'ABLATION_DESIGN_REPORT.md', 'ABLATION_PLAN.yml')
ELIGIBLE='eligible_mtDNA'
ARMS=('off','on')
CONTRASTS=(('M1','M0'),('M3','M2'),('M2','M0'),('M3','M1'),('M3','M0'))
SCOPE='ABLATION_COMPLETE_WITH_SCOPE_LIMITATIONS_READY_FOR_MANUSCRIPT'


def records(path):
    with path.open(newline='') as h:
        yield from csv.DictReader(h,delimiter='\t')


def contract():
    yaml=resource_path(DESIGN/'ABLATION_PLAN.yml')
    parser=sys.executable
    p=json.loads(subprocess.check_output([parser,'-B','-c',
        'import json,sys,yaml; print(json.dumps(yaml.safe_load(open(sys.argv[1]))))',str(yaml)],text=True))
    assert p['status']=='ABLATION_DESIGN_READY_WITH_SCOPE_LIMITATIONS'
    assert list(p['configurations'])==['M0','M1','M2','M3']
    assert [(r['nuclear'],r['denominator']) for r in p['configurations'].values()]==[
        ('off','nominal'),('on','nominal'),('off','callable'),('on','callable')]
    assert [r['id'] for r in p['endpoints']]==['GATE','CONTRIB','A260','B701','SITE']
    d=resource_path(DESIGN/'ABLATION_DESIGN_REPORT.md').read_text()
    assert all(x in d for x in ('M0–M3','260','701','641','dix clés','F04 non nécessaire','read_evidence == "mt"',p['status']))
    w=load_workbook(resource_path(DESIGN/'ABLATION_DESIGN.xlsx'),read_only=True,data_only=True)
    assert [list(r) for r in list(w['Sites A prédéfinis'].values)[1:]]==p['sources']['A']['qualified_keys']
    assert [r[0] for r in list(w['Configurations'].values)[1:]]==list(p['configurations'])
    w.close()
    p['parameters']['rscript'] = os.environ.get('RSCRIPT', p['parameters']['rscript'])
    return p


def key(row):
    return (row['candidate_subject_id'],row['locus'])


def poskey(row):
    return row['read_id'],int(row['reference_position'])


def truthkey(row):
    return row['synthetic_read_id'],int(row['reference_position'])


def lock_evidence(path,lock):
    item=lock[path.as_posix()]
    assert resource_path(path).stat().st_size==int(item['size_bytes']) and digest(path)==item['sha256'], path


def prepare(plan,work):
    s=plan['sources']; a=s['AB_common']; base=Path(a['circular_directory']); inc=work/'input'; inc.mkdir()
    ab=inc/'AB'; ab.mkdir(); c=inc/'C'; c.mkdir()
    lock=unique(tsv(resource_path(base/a['lock'])),'path')
    for rel in (*a['data'],'native/primary_membership.tsv','synthetic_snv_performance.tsv','synthetic_primary_callability_performance.tsv'):
        lock_evidence(base/rel,lock)
    archived = Path('benchmark/kaggle_identity/archived_nuclear_v1')
    proof = json.loads(resource_path(archived/'provenance.json').read_text())
    assert proof['archive_sha256']==a['complete_nuclear_archive_sha256']
    assert set(proof['matching_members'])==set(a['matching_members'])
    for member,sha in proof['matching_members'].items():
        assert sha==lock[(base/member).as_posix()]['sha256']
    payload = resource_path(archived/'nuclear.paf').read_bytes()
    assert sha256(payload).hexdigest()==proof['nuclear_member_sha256']==a['nuclear_member_sha256']
    assert (proof['queries'],proof['target_sequences'],proof['target_length'])==(780,190,3099441038)
    receipt,seal=integrity()
    assert receipt['kernel_version']==2 and seal['input_ids']==51
    csrc=Path(s['C']['native_directory'])
    for f,rel in [('metrics.tsv','trim/native/metrics.tsv'),('mt.paf','mt/native/mt.paf'),('nuclear.paf','nuclear/native/nuclear.paf')]:
        shutil.copyfile(resource_path(csrc/rel),c/f)
    f01=unique(tsv(resource_path(Path(s['C']['decision_reference']))),'id'); ref=unique(jsonl(Path(s['C']['reference'])),'id')
    assert f01.keys()==ref.keys() and len(f01)==51
    for id,r in ref.items():
        f=f01[id]
        assert (f['panneau'],f['lot'],f['bloc'],f['reference_class_status'])==(r['panel'],r['lot'],r['block'],r['status'])
        assert json.loads(f['reference_classes_admissibles'])==r['admissible']
    assert sum(r['status']=='PARTIALLY_ADJUDICABLE' for r in ref.values())==5
    truth=unique(tsv(resource_path(Path(a['read_truth']))),'synthetic_read_id')
    metrics=unique([{**r,'read_id':r['filename'].removesuffix('.ab1')} for r in tsv(resource_path(base/'native/metrics.tsv'))],'read_id')
    assert len(metrics)==a['input_reads'] and len({key(r) for r in metrics.values()})==a['input_subject_locus_units']
    assert metrics.keys()==truth.keys()
    for id,r in metrics.items():
        assert r['candidate_subject_id']==truth[id]['synthetic_subject_id'] and r['locus']==truth[id]['locus']
    members={k:r for k,r in metrics.items() if r['locus'] in plan['parameters']['mt_loci']}
    assert len(members)==a['eligibility_reads'] and len({key(r) for r in members.values()})==a['eligibility_subject_locus_units']
    other=[r for k,r in metrics.items() if k not in members]
    assert {r['locus'] for r in other}=={a['unconfigured_locus']['label']}
    assert len(other)==a['unconfigured_locus']['reads'] and len({key(r) for r in other})==a['unconfigured_locus']['subject_locus_units']
    write_tsv(ab/'metrics.tsv',list(members.values()))
    shutil.copyfile(resource_path(base/'native/trimmed.tsv'),ab/'trimmed.tsv')
    with (ab/'nuclear.paf').open('wb') as h:
        for line in payload.splitlines(keepends=True):
            if line.split(b'\t',1)[0].decode() in members: h.write(line)
    types=Counter(); alignment_members=set(); spans=defaultdict(list)
    with (ab/'mt.paf').open('w') as h:
        for line in resource_path(base/'native/mt.paf').read_text().splitlines():
            f=line.split('\t'); id=f[0]
            assert id in metrics and int(f[1])==int(metrics[id]['trimmed_length'])
            typ,=[t for t in f[12:] if t.startswith('tp:A:')]; types[typ]+=1
            assert 0<=int(f[7])<int(f[8])<=16569 and any(t.startswith('cg:Z:') for t in f[12:])
            spans[id].append((int(f[7])+1,int(f[8])))
            if id in members:
                alignment_members.add(id); h.write(line+'\n')
    assert set(types)=={'tp:A:P'}
    sampled={}
    for id in sorted(alignment_members): sampled.setdefault(truth[id]['scenario'],id)
    write_tsv(inc/'replay.tsv',[dict(read_id=id,scenario=sc) for sc,id in sorted(sampled.items())])

    # The historical routine derives membership without consulting predictions.
    spec=importlib.util.spec_from_file_location('synthetic_membership',BENCH/'scripts/evaluate_synthetic_level_a.py')
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    audit=mod.audit(); A=audit['positives']; del audit
    B=tsv(resource_path(Path(s['B']['membership'])))
    assert len(A)==len(set(map(truthkey,A)))==260 and len(B)==len(set(map(truthkey,B)))==701
    assert Counter(r['expected_callable'] for r in B)=={'TRUE':640,'FALSE':61}
    assert sum(r['locus'] in plan['parameters']['mt_loci'] for r in B)==641
    frozen=s['A']['qualified_keys']
    assert Counter((r['locus'],int(r['reference_position']),r['reference_base'],r['alternate_base']) for r in A)=={
        tuple(row[:4]):row[-1] for row in frozen}
    sites=[dict(locus=locus,reference_position=pos,REF=ref,ALT=alt,expected_A=n) for locus,pos,ref,alt,n in frozen]
    write_tsv(inc/'sites.tsv',sites)
    target={(r['locus'],r['reference_position']) for r in sites}
    locked=set(map(truthkey,A+B)); wanted=set(sampled.values()); observed={}; replay_expected={}; projection=[]
    for r in records(base/'native/positions.tsv'):
        id,pos=poskey(r)
        m=metrics[id]; k=(id,pos)
        assert any(a<=pos<=b for a,b in spans[id]),k
        if k in locked:
            assert k not in observed; observed[k]=r
        if id in wanted:
            assert k not in replay_expected; replay_expected[k]=r
        if (m['locus'],pos) in target:
            projection.append({**r,'candidate_subject_id':m['candidate_subject_id'],'locus':m['locus']})
    assert len(projection)==len({poskey(r) for r in projection})
    write_tsv(inc/'positions_at_locked_sites.tsv',projection)
    return inc,truth,metrics,members,other,f01,ref,A,B,sites,observed,replay_expected


def native(policy_path,plan,inputs,work):
    out=work/'policy'; out.mkdir()
    subprocess.run([plan['parameters']['rscript'],'--vanilla',str(policy_path),str(inputs),str(out)],check=True)
    return out


def compare_replay(expected,path):
    actual={poskey(r):r for r in tsv(path)}
    assert actual.keys()==expected.keys()
    for k,a in actual.items():
        assert a==expected[k],k
    return len({id for id,pos in actual}),len(actual)


def pair_results(path,ctx):
    _,truth,metrics,members,_,f01,ref,*_=ctx
    units=[]; reads=[]; guards=[]
    for cohort in ('AB','C'):
        u0,u1=[unique([{**r,'key':'\t'.join(key(r))} for r in tsv(path/f'{cohort}_{arm}_units.tsv')],'key') for arm in ARMS]
        r0,r1=[unique(tsv(path/f'{cohort}_{arm}_reads.tsv'),'filename') for arm in ARMS]
        assert u0.keys()==u1.keys() and r0.keys()==r1.keys()
        assert (len(u0),len(r0))==((580,660) if cohort=='AB' else (51,51))
        assert {f.removesuffix('.ab1') for f in r1}==(members.keys() if cohort=='AB' else f01.keys())
        for arm in ARMS:
            g,=tsv(path/f'{cohort}_{arm}_guard.tsv'); guards.append({k:int(v) if k in ('eligible','orphan','contributors') else v for k,v in g.items()})
        by_unit=defaultdict(list)
        common_fields=('candidate_subject_id','group','locus','trimmed_length','mtdna_mapped','mtdna_aligned_query_bases',
                       'mtdna_query_coverage','mtdna_identity','mtdna_alignment_score','expected_locus_overlap')
        for f,v1 in r1.items():
            v0=r0[f]; id=f.removesuffix('.ab1'); k='\t'.join(key(v1))
            assert all(v0[x]==v1[x] for x in common_fields),f
            assert u1[k]['group']==u0[k]['group']==v1['group']
            native0=v0['contributing']=='TRUE'; native1=v1['contributing']=='TRUE'
            q=dict(univers=cohort,read_id=id,sujet=v1['candidate_subject_id'],locus=v1['locus'],
                   panneau=f01[id]['panneau'] if cohort=='C' else 'AB',lot=f01[id]['lot'] if cohort=='C' else '',
                   bloc=f01[id]['bloc'] if cohort=='C' else '',
                   scenario=f01[id]['scenario_construction'] if cohort=='C' else truth[id]['scenario'],
                   provenance=f01[id]['provenance'] if cohort=='C' else truth[id]['true_source_origin'],
                   L=int(v1['trimmed_length']),preuve_off=v0['read_analytical_evidence'],preuve_on=v1['read_analytical_evidence'],
                   changement_preuve=v0['read_analytical_evidence']!=v1['read_analytical_evidence'],
                   contribue_off=native0,contribue_on=native1,changement_contribution=native0!=native1,
                   veto_off=None if native0 else 'sujet' if u0[k]['analytical_status']!=ELIGIBLE else 'preuve_read',
                   veto_on=None if native1 else 'sujet' if u1[k]['analytical_status']!=ELIGIBLE else 'preuve_read',
                   mt_mapped=v1['mtdna_mapped']=='TRUE', mt_I=float(v1['mtdna_identity']) if v1['mtdna_identity']!='NA' else None,
                   mt_C=float(v1['mtdna_query_coverage']) if v1['mtdna_query_coverage']!='NA' else None,
                   mt_B=int(v1['mtdna_aligned_query_bases']) if v1['mtdna_aligned_query_bases']!='NA' else None,
                   complexe_sujet_off=v0['subject_input_complex']=='TRUE',complexe_sujet_on=v1['subject_input_complex']=='TRUE',
                   complexe_read_off=v0['complex_alignment']=='TRUE',complexe_read_on=v1['complex_alignment']=='TRUE',
                   nuc_mapped_on=v1['nuclear_mapped']=='TRUE',nuc_I_on=float(v1['nuclear_identity']) if v1['nuclear_identity']!='NA' else None,
                   nuc_C_on=float(v1['nuclear_query_coverage']) if v1['nuclear_query_coverage']!='NA' else None,
                   nuc_B_on=int(v1['nuclear_aligned_query_bases']) if v1['nuclear_aligned_query_bases']!='NA' else None)
            by_unit[k].append(q); reads.append(q)
        for k,v1 in u1.items():
            v0=u0[k]; rr=by_unit[k]; who=rr[0]; status0=v0['analytical_status']; status1=v1['analytical_status']
            assert len(rr)==int(v1['number_reads'])==int(v0['number_reads'])
            assert sum(r['contribue_off'] for r in rr)==int(v0['contributing_reads'])
            assert sum(r['contribue_on'] for r in rr)==int(v1['contributing_reads'])
            row=dict(univers=cohort,sujet=who['sujet'],locus=who['locus'],panneau=who['panneau'],lot=who['lot'],bloc=who['bloc'],
                     scenario=who['scenario'],provenance=who['provenance'],reads=[r['read_id'] for r in rr],n_reads=len(rr),
                     statut_off=status0,statut_on=status1,motif_off=v0['analytical_reason'],motif_on=v1['analytical_reason'],
                     eligible_off=status0==ELIGIBLE,eligible_on=status1==ELIGIBLE,
                     changement_statut=status0!=status1,changement_motif=v0['analytical_reason']!=v1['analytical_reason'],
                     changement_eligibilite=(status0==ELIGIBLE)!=(status1==ELIGIBLE),
                     contributeurs_off=int(v0['contributing_reads']),contributeurs_on=int(v1['contributing_reads']),
                     orphelin_off=v0['orphan']=='TRUE',orphelin_on=v1['orphan']=='TRUE')
            if cohort=='C':
                id=who['read_id']; rr0=ref[id]; ff=f01[id]
                assert len(rr)==1 and status1==ff['decision_native'] and v1['analytical_reason']==ff['motif_natif']
                allowable=json.loads(ff['decisions_reference_admissibles'])
                binary={s==ELIGIBLE for s in allowable}
                row.update(ref_statut_classe=rr0['status'],ref_classe=rr0['label'],ref_classes_admissibles=rr0['admissible'],
                           ref_statuts_admissibles=allowable,ref_appartenance=next(iter(binary)) if len(binary)==1 else None,
                           preuve_reference=rr0['reason'])
                for arm,status in [('off',status0),('on',status1)]:
                    row['ref_statut_compatible_'+arm]=status in allowable
                    row['ref_accord_statut_'+arm]=(status==allowable[0]) if len(allowable)==1 else None
                    row['ref_accord_binaire_'+arm]=((status==ELIGIBLE)==row['ref_appartenance']) if len(binary)==1 else None
            units.append(row)
    return units,reads,guards


def ab_membership(ctx,reads,plan):
    *_,A,B,sites,observed,replay_expected=ctx
    reads=unique([r for r in reads if r['univers']=='AB'],'read_id')
    ca=set(plan['parameters']['callable_statuses'])
    Arows=[]; Brows=[]
    for t in A:
        p=observed.get(truthkey(t),{}); id=t['synthetic_read_id']
        exact=(p.get('call_status')=='variant' and p.get('variant_type')=='substitution' and
               p.get('reference_base')==t['reference_base'] and p.get('observed_base')==t['alternate_base'])
        row=dict(read_id=id,sujet=t['synthetic_subject_id'],locus=t['locus'],scenario=t['scenario'],
                 position=int(t['reference_position']),REF=t['reference_base'],ALT=t['alternate_base'],
                 projection_exacte=exact,etat_projection=p.get('call_status','absent'),obs_ALT=p.get('observed_base'))
        for arm in ARMS:
            r=reads[id]
            sel=r['contribue_'+arm]
            row['recupere_'+arm]=sel and exact
            row['issue_'+arm]='recupere' if sel and exact else 'perte_selec_'+r['veto_'+arm] if not sel else 'perte_projection'
        Arows.append(row)
    for t in B:
        id=t['synthetic_read_id']; p=observed.get(truthkey(t)); obs=p['call_status'] if p else 'not_callable'
        row=dict(read_id=id,sujet=t['synthetic_subject_id'],locus=t['locus'],scenario=t['scenario'],
                 position=int(t['reference_position']),REF=t['reference_base'],ALT=t['alternate_base'],
                 callable_attendu=t['expected_callable']=='TRUE',callable_projection=obs in ca,etat_projection=obs,
                 ligne_projection=p is not None,obs_base=p['observed_base'] if p else None,scope_natif=id in reads)
        for arm in ARMS:
            r=reads.get(id)
            row['etat_apres_selection_'+arm]=(obs if r['contribue_'+arm] else 'filtre_'+r['veto_'+arm]) if r else 'locus_non_configure'
        Brows.append(row)
    assert len(Arows)==sum(r['projection_exacte'] for r in Arows)==260
    assert len(Brows)==701 and all(r['callable_attendu']==r['callable_projection'] for r in Brows)
    return Arows,Brows


def site_results(path,sites,guards):
    output=[]; comparisons=[]; calls=[]
    for arm in ARMS:
        g=next(g for g in guards if g['cohort']=='AB' and g['arm']==arm)
        file=path/f'AB_{arm}_site_calls.tsv'
        assert file.exists()==(g['guard']=='pass')
        by=defaultdict(list)
        if file.exists():
            seen=set()
            for r in tsv(file):
                pos=int(r['reference_position']); k=(r['candidate_subject_id'],r['locus'],pos)
                assert k not in seen; seen.add(k)
                z={**r,'bras_nucleaire':arm,'reference_position':pos,'callable':r['callable']=='TRUE'}
                calls.append(z); by[(r['locus'],pos)].append(z)
        for site in sites:
            out={**site,'bras_nucleaire':arm,'garde_caller':g['guard']}
            if g['guard']=='pass':
                ss=by[site['locus'],site['reference_position']]
                K=sum(r['call_status']=='variant' and r['variant_type']=='substitution' and r['subject_base']==site['ALT'] and r['reference_base']==site['REF'] for r in ss)
                Dnom=len(ss); Dcall=sum(r['callable'] for r in ss)
                ct=Counter(r['call_status'] for r in ss)
                assert all(r['reference_base']==site['REF'] for r in ss)
                assert K<=Dcall<=Dnom and Dcall==ct['reference']+ct['variant']+ct['deletion']
                out.update(K=K,D_nom=Dnom,D_call=Dcall,ecart_D=Dnom-Dcall,reference=ct['reference'],
                           autres_callables=Dcall-K-ct['reference'],non_callables=Dnom-Dcall,
                           bas_Q=ct['low_quality'],ambigus=ct['ambiguous'],discordants=ct['discordant'],non_projetes_ou_non_callables=ct['not_callable'],
                           proportion_nom=Fraction(K,Dnom) if Dnom else None,proportion_call=Fraction(K,Dcall) if Dcall else None,
                           appel_sha256=sha256(json.dumps(sorted((r['candidate_subject_id'],r['call_status'],r['subject_base'],r['variant_type'])
                                                for r in ss)).encode()).hexdigest())
            output.append(out)
    for item in sites:
        arms={r['bras_nucleaire']:r for r in output if all(r[k]==v for k,v in item.items())}
        views={m:(arms[a],d) for m,a,d in [('M0','off','nom'),('M1','on','nom'),('M2','off','call'),('M3','on','call')]}
        for x,y in CONTRASTS:
            a,va=views[x]; b,vb=views[y]
            row={**item,'contraste':f'{x}-{y}','garde_gauche':a['garde_caller'],'garde_droite':b['garde_caller']}
            if a['garde_caller']==b['garde_caller']=='pass':
                p=a['proportion_'+va]; q=b['proportion_'+vb]
                row.update(K_gauche=a['K'],K_droite=b['K'],D_gauche=a['D_'+va],D_droite=b['D_'+vb],
                           proportion_gauche=p,proportion_droite=q,delta_K=a['K']-b['K'],delta_D=a['D_'+va]-b['D_'+vb],
                           delta_proportion=p-q if p is not None and q is not None else None,
                           appels_identiques=a['appel_sha256']==b['appel_sha256'])
                if a['bras_nucleaire']==b['bras_nucleaire']:
                    assert row['appels_identiques'] and row['delta_K']==0
            comparisons.append(row)
    return output,comparisons,calls


def summaries(units,reads):
    def stats(label,uu,rr):
        d=dict(groupe=label,unites=len(uu),reads=len(rr),
               statuts_changes=sum(r['changement_statut'] for r in uu), motifs_changes=sum(r['changement_motif'] for r in uu),
               appartenance_changee=sum(r['changement_eligibilite'] for r in uu),
               preuves_reads_changees=sum(r['changement_preuve'] for r in rr),contribution_changee=sum(r['changement_contribution'] for r in rr))
        for arm in ARMS:
            d['eligibles_'+arm]=sum(r['eligible_'+arm] for r in uu)
            d['reads_d_unites_eligibles_'+arm]=sum(r['n_reads'] for r in uu if r['eligible_'+arm])
            d['contributeurs_'+arm]=sum(r['contribue_'+arm] for r in rr)
            d['orphelins_'+arm]=sum(r['orphelin_'+arm] for r in uu)
            if uu[0]['univers']=='C':
                for name in ('statut','binaire'):
                    items=[r['ref_accord_'+name+'_'+arm] for r in uu]; n=sum(v is not None for v in items)
                    j=sum(v is True for v in items)
                    d['ref_'+name+'_nunique']=n
                    d['ref_'+name+'_accords_'+arm]=j
                    d['ref_'+name+'_accord_'+arm]=Fraction(j,n) if n else None
                parts=[r for r in uu if r['ref_statut_classe']=='PARTIALLY_ADJUDICABLE']
                d['ref_partiels']=len(parts)
                d['ref_partiels_compatibles_'+arm]=sum(r['ref_statut_compatible_'+arm] for r in parts)
        return d

    ab=[r for r in units if r['univers']=='AB']; rab=[r for r in reads if r['univers']=='AB']
    cc=[r for r in units if r['univers']=='C']; rc=[r for r in reads if r['univers']=='C']
    panel_table=[stats('A/B ensemble',ab,rab),*[stats('A/B '+l,[r for r in ab if r['locus']==l],[r for r in rab if r['locus']==l]) for l in ('DLOOP','MTCYB')]]
    groups=[('C ensemble descriptif',cc,rc)]
    for (p,l),label in PANELS.items():
        groups.append((label,[r for r in cc if (r['panneau'],r['lot'])==(p,l)],[r for r in rc if (r['panneau'],r['lot'])==(p,l)]))
    panel_table.extend(stats(label,u,r) for label,u,r in groups)
    core=next(x for x in groups if x[0]=='Cœur test')
    blocks=[stats(b,[r for r in core[1] if r['bloc']==b],[r for r in core[2] if r['bloc']==b]) for b in sorted({r['bloc'] for r in core[1]})]
    assert len(blocks)==12 and sum(r['unites'] for r in blocks)==20
    weighted={'groupe':'Cœur test, poids égal par bloc','blocs':len(blocks),'reads':20}
    for arm in ARMS:
        for name in ('eligibles','contributeurs'):
            weighted[name+'_'+arm]=sum(Fraction(b[name+'_'+arm],b['unites']) for b in blocks)/len(blocks)
        for name in ('statut','binaire'):
            eligible=[b for b in blocks if b['ref_'+name+'_nunique']]
            weighted['accord_'+name+'_'+arm]=sum(b['ref_'+name+'_accord_'+arm] for b in eligible)/len(eligible)
            weighted['couverture_'+name]=sum(Fraction(b['ref_'+name+'_nunique'],b['unites']) for b in blocks)/len(blocks)
    trans=[]
    for label,u,rr in [('A/B ensemble',ab,rab),*groups]:
        for field,items,off,on in [('Statut sujet-locus',u,'statut_off','statut_on'),('Motif sujet-locus',u,'motif_off','motif_on'),
                                   ('Appartenance',u,'eligible_off','eligible_on'),('Preuve read',rr,'preuve_off','preuve_on'),
                                   ('Contribution',rr,'contribue_off','contribue_on')]:
            ct=Counter((r[off],r[on]) for r in items)
            trans.extend(dict(groupe=label,niveau=field,masque=a,natif=b,n=n,denominateur=len(items)) for (a,b),n in sorted(ct.items()))
    return panel_table,blocks,weighted,trans


def score_ab(A,B):
    aps=[]; bps=[]
    for locus in ('ALL','DLOOP','MTCYB'):
        items=[r for r in A if locus=='ALL' or r['locus']==locus]
        for arm in ARMS:
            c=Counter(r['issue_'+arm] for r in items)
            aps.append(dict(locus=locus,bras=arm,inscrits=len(items),recuperes=c['recupere'],
                            perte_selection_sujet=c['perte_selec_sujet'],perte_selection_read=c['perte_selec_preuve_read'],
                            perte_projection=c['perte_projection'],echecs=0,proportion=Fraction(c['recupere'],len(items))))
    for locus in ('ALL','DLOOP','MTCYB','NUMT'):
        items=[r for r in B if locus=='ALL' or r['locus']==locus]
        truth=Counter((r['callable_attendu'],r['callable_projection']) for r in items)
        bps.append(dict(locus=locus,phase='avant_portes',inscrits=len(items),VP=truth[True,True],VN=truth[False,False],
                        FP=truth[False,True],FN=truth[True,False],reference=sum(r['etat_projection']=='reference' for r in items),
                        variant=sum(r['etat_projection']=='variant' for r in items),
                        deletion=sum(r['etat_projection']=='deletion' for r in items),ambigus=sum(r['etat_projection']=='ambiguous' for r in items),
                        bas_Q=sum(r['etat_projection']=='low_quality' for r in items),
                        non_callables=sum(r['etat_projection']=='not_callable' for r in items),
                        projection_absente=sum(not r['ligne_projection'] for r in items),filtres_sujet=0,filtres_read=0,echecs=0))
    for arm in ARMS:
        for locus in ('ALL','DLOOP','MTCYB'):
            items=[r for r in B if r['scope_natif'] and (locus=='ALL' or r['locus']==locus)]
            c=Counter(r['etat_apres_selection_'+arm] for r in items)
            bps.append(dict(locus=locus,phase='apres_portes_'+arm,inscrits=len(items),reference=c['reference'],variant=c['variant'],
                            deletion=c['deletion'],ambigus=c['ambiguous'],bas_Q=c['low_quality'],non_callables=c['not_callable'],
                            filtres_sujet=c['filtre_sujet'],filtres_read=c['filtre_preuve_read'],echecs=0))
    return aps,bps


def make_figure(output,sites,contrasts):
    a=[r for r in sites if r['bras_nucleaire']=='on']
    if len(a)!=10 or any('proportion_call' not in r or r['proportion_call'] is None for r in a):
        return False
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10.3,5),sharey=True,layout='constrained',width_ratios=(1,1.05))
    y=np.arange(len(a)); color_off='#576f82'; color_on='#ba5937'
    for axis,ticks,lab in ((ax,('D_nom','D_call'),'Sujets-locus au dénominateur'),
                           (bx,('proportion_nom','proportion_call'),'Proportion d’ALT rapportés (%)')):
        step=1 if axis is ax else 100
        l,r=([float(s[k])*step for s in a] for k in ticks)
        axis.hlines(y,l,r,color='#a8b7bd',lw=1.4)
        axis.scatter(l,y,s=28,color=color_off,label='Nominal · M1',zorder=2)
        axis.scatter(r,y,s=30,marker='D',color=color_on,label='Callable · M3',zorder=2)
        axis.axhline(4.5,lw=.8,color='#d5dcdf'); axis.set_xlabel(lab)
        axis.spines[['right','top']].set_visible(False)
        axis.grid(axis='x',color='#e3e8eb',linewidth=.65,zorder=0)
    ax.set(yticks=y,yticklabels=[f"{s['locus']} {s['reference_position']} {s['REF']}→{s['ALT']}" for s in a])
    ax.invert_yaxis(); bx.legend(frameon=False,loc='lower right',fontsize=9)
    fig.suptitle('A/B synthétique · Effet du dénominateur aux dix clés SNV fixées',fontsize=13)
    folder=output/'figures'; folder.mkdir()
    for ext in ('png','svg'): fig.savefig(folder/f'denominateurs_sites.{ext}',dpi=350 if ext=='png' else None)
    plt.close(fig)
    write_tsv(folder/'denominateurs_sites.tsv',a)
    return True


def mdtable(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |',
                     *['| '+' | '.join(map(str,r))+' |' for r in rows]])


def percent(value, digits=1):
    return 'NA' if value is None else f'{float(value)*100:.{digits}f} %'.replace('.',',')


def report(tables,replay,fig):
    panels,blocks,weighted,transitions,aps,bps,sites,contrast,guards,units,reads,calls=tables
    ab,c,heart=(next(r for r in panels if r['groupe']==g) for g in ('A/B ensemble','C ensemble descriptif','Cœur test'))
    guard={(r['cohort'],r['arm']):r for r in guards}
    assert ab['eligibles_on']==ab['eligibles_off']==540 and ab['contributeurs_on']==ab['contributeurs_off']==600
    assert ab['preuves_reads_changees']==ab['statuts_changes']==ab['motifs_changes']==ab['appartenance_changee']==0
    assert c['statuts_changes']==c['motifs_changes']==35 and c['appartenance_changee']==0
    assert c['eligibles_on']==c['eligibles_off']==10 and c['preuves_reads_changees']==37 and c['contribution_changee']==2
    assert c['ref_statut_accords_off']==15 and c['ref_statut_accords_on']==45
    assert c['ref_binaire_accords_off']==c['ref_binaire_accords_on']==49
    assert c['ref_partiels_compatibles_off']==2 and c['ref_partiels_compatibles_on']==5
    assert heart['ref_statut_accords_off']==0 and heart['ref_statut_accords_on']==20
    assert weighted['accord_statut_off']==0 and weighted['accord_statut_on']==1
    assert {r['sujet'] for r in units if r['orphelin_on']}=={'D:CHIMERE','D:CHIM_NUC_MT'}
    assert guard['AB','on']['guard']==guard['AB','off']['guard']==guard['C','off']['guard']=='pass'
    assert guard['C','on']['guard']=='eligible_without_mt_contributor'
    assert all(r['recuperes']==r['inscrits'] and not r['perte_projection'] for r in aps)
    b=next(r for r in bps if r['locus']=='ALL' and r['phase']=='avant_portes')
    bpost=next(r for r in bps if r['locus']=='ALL' and r['phase']=='apres_portes_on')
    assert (b['VP'],b['VN'],b['FP'],b['FN'])==(640,61,0,0) and bpost['filtres_sujet']==20
    assert all(r['appels_identiques'] and r['delta_K']==0 for r in contrast)
    csite=[r for r in sites if r['bras_nucleaire']=='on']
    assert sum(r['D_nom'] for r in csite)==2700 and sum(r['D_call'] for r in csite)==1258
    assert all(r['autres_callables']==0 for r in csite)
    d08_count=sum(r['candidate_subject_id'].startswith('SYN_D08_') for r in calls if r['bras_nucleaire']=='on' and
                  r['reference_position']==16223 and r['call_status']=='variant' and r['subject_base']=='G')
    assert d08_count==19
    panelmd=mdtable(['Panneau C','Unités','Statuts changés','Éligibles masqué → natif','Contributeurs masqué → natif','Accord statut F01 masqué → natif'],
                 [(r['groupe'],r['unites'],r['statuts_changes'],f"{r['eligibles_off']} → {r['eligibles_on']}",
                   f"{r['contributeurs_off']} → {r['contributeurs_on']}",
                   f"{r['ref_statut_accords_off']}/{r['ref_statut_nunique']} → {r['ref_statut_accords_on']}/{r['ref_statut_nunique']}")
                  for r in panels if 'ref_statut_nunique' in r and not r['groupe'].startswith('C ensemble')])
    smd=mdtable(['Locus','Position','REF→ALT','K','D nominal','D callable','REF','Autres callables','Non callables','Nominal','Callable'],
          [(r['locus'],r['reference_position'],r['REF']+'→'+r['ALT'],r['K'],r['D_nom'],r['D_call'],r['reference'],r['autres_callables'],
            r['non_callables'],percent(r['proportion_nom']),percent(r['proportion_call'])) for r in csite])
    figure='![Effet du dénominateur aux dix clés SNV prédéfinies](figures/denominateurs_sites.png)\n\n[Données sources](figures/denominateurs_sites.tsv) · [Version vectorielle](figures/denominateurs_sites.svg)\n' if fig else ''
    return f'''# F03 — Ablation finale du contrôle NUMT et de la callabilité

**Le contrôle nucléaire a changé le motif de sélection et la contribution de deux reads dans C v2, sans modifier l’appartenance sujet-locus.** Dans A/B, il a conservé exactement les mêmes unités, reads et appels. Aux dix sites SNV fixés, la callabilité a réduit les dénominateurs de 40 à 240 sujets selon le site. Les numérateurs sont identiques dans les quatre configurations.

## Méthodes et intégrité

Application des cinq endpoints prédéfinis dans F02. M0 désactive le signal nucléaire et utilise le dénominateur nominal. M1 restaure le contrôle nucléaire. M2 applique le dénominateur callable à la sélection M0. M3 associe les deux composantes. M0 est un comparateur interne. Le scénario `primary`, Mott 0,02, le seuil Q20, le rCRS, la circularité et les règles SNV sont communs. [Contrat F02](../final_02_ablation_design/ABLATION_PLAN.yml)

Le harness évalue les expressions R de production pour les deux routes. Après validation des PAF archivés, le bras masqué transmet une vue typée vide des données nucléaires aux expressions isolées. Le fichier PAF reste intact. Les règles propres à chaque route reconstruisent la complexité mt seule, avec les bornes circulaires de la route considérée. La porte du caller conserve la jointure à `eligible_mtDNA` et l’exigence d’une preuve read `mt`. Les comparaisons de dénominateur réutilisent une même réconciliation par bras nucléaire. [Harness R](ablate_policy.R) · [Script de reproduction](reproduce.py)

Les cinq membres communs A/B et Kaggle v1 sont identiques. Le PAF nucléaire v1 est scellé et provient du GRCh38.p14 nucléaire complet. Le sceau C v2 et le gel de sa référence concordent. Le bras natif C reproduit les **51 statuts et motifs de F01**. Les univers qualifiés contiennent 260 événements A et 701 observations B. Les dix clés A (locus, position, REF, ALT) correspondent aux domaines cibles. Le contrôle de projection a retrouvé **{replay[1]} observations identiques sur {replay[0]} reads** sélectionnés par scénario, à partir des CIGAR archivés. Le locus synthétique non configuré `NUMT` reste dans l’inventaire pour 140 reads et 120 unités, sans réattribution de locus. Les cinq références partielles de C restent sous forme d’ensembles. [Classeur et traçabilité](ABLATION_FINAL_RESULTS.xlsx) · [Inventaire A/B](inventaire_ab.tsv)

## GATE et CONTRIB

**A/B.** Les deux bras sélectionnent **540/580 sujets-locus et 600/660 reads**. Les 40 autres sujets-locus restent `insufficient_information` et leurs 60 reads sont non informatifs. Les statuts, motifs, preuves read et identifiants des contributeurs restent identiques. Chaque unité éligible a au moins un contributeur dans les deux bras.

**C v2.** Les mêmes **10/51 unités** sont éligibles sous les deux politiques. Le contrôle nucléaire modifie **35/51 statuts et motifs**. Les 29 transitions depuis `insufficient_information` et quatre depuis `excluded_low_mt_support` aboutissent à `excluded_nuclear_signal`. Deux autres passent de `excluded_low_mt_support` à `excluded_complex_alignment`. Les preuves changent pour **37/51 reads**. Les transitions vers la preuve nucléaire ou complexe concernent les 35 précédents. Deux autres reads passent de la preuve `mt` à `uncertain`. [Transitions détaillées](transitions.tsv)

{panelmd}

Au cœur test, les 20 unités restent hors du jeu mt dans les deux bras et aucun read ne contribue. Le bras natif restitue à tous le statut de référence `excluded_nuclear_signal`. Le bras masqué restitue zéro statut détaillé sur 20 et les 20 décisions binaires. L’accord détaillé à poids égal sur 12 blocs est **{percent(weighted['accord_statut_off'])} → {percent(weighted['accord_statut_on'])}**. L’accord binaire à poids égal reste **100 %**. La couverture décisionnelle détaillée et binaire est de 100 % dans les deux bras. Dans C ensemble, les accords détaillés sont **15/46 → 45/46**. Les 49 appartenances déterminées concordent dans les deux bras. Les statuts reproduits appartiennent à l’ensemble de référence pour **2/5 → 5/5** cas partiels. Cette compatibilité ne transforme aucun ensemble en label ponctuel. [Blocs et sélections C](selection_c.tsv)

**Garde native C.** `D:CHIMERE` et `D:CHIM_NUC_MT` restent éligibles au niveau sujet-locus, mais leurs preuves read passent de `mt` à `uncertain`. Les deux hits natifs couvrent chacun 0,50 du fragment à identité 1. La préférence mt exigée au niveau read face à un nucléaire crédible n’est pas satisfaite. Les contributeurs passent donc de **10/51 à 8/51**. Dans le bras natif, les deux unités éligibles sans contributeur déclenchent la garde. Elles ont une appartenance de référence indéterminée. Ces résultats indiquent un changement du filtrage et un arrêt du caller sur ce lot. Aucun variant C n’a été appelé dans cette étude. [Garde et issues](gardes_et_na.tsv) · [Preuves et contribution](contribution_reads.tsv)

## A260 et B701

**A260.** Les deux bras conservent **260/260 substitutions exactes au niveau read–position–REF/ALT** après les portes (140/140 D-loop, 120/120 MT-CYB). Pertes par sélection, pertes par projection et échecs sont tous nuls. L’ablation préserve donc les événements qualifiés de A. [Événements individuels](a260.tsv)

**B701.** Avant sélection, **640/640 observations attendues callables** le sont, et **61/61 attendues non callables** le restent. Les états observés se répartissent en 360 `reference`, 280 `variant`, 40 `ambiguous`, 1 `low_quality` et 20 `not_callable`. Dans les deux loci configurés, **580/641** observations sont callables et retenues sous les deux bras (300 REF et 280 variantes). Parmi les 61 autres, 40 demeurent ambiguës, une reste sous Q20, et 20 appartiennent à des unités filtrées avant l’appel. Les deux parcours produisent le même tableau. Les 60 lignes `NUMT` restent dans le contrôle qualifié avant les portes uniquement. La callabilité décrit la qualité d’une observation de position. Un état non callable ne constitue pas un appel de référence. [Observations et états](b701.tsv)

## Dénominateurs et contrastes

Les deux bras A/B passent la garde native. Aux dix clés, une réconciliation par bras utilise exactement les mêmes contributeurs. Le contrôle des fichiers par site confirme **10/10 ensembles d’appels identiques entre bras et 10/10 numérateurs K identiques**. Les deux vues de chaque bras conservent les mêmes états et le même K. Le dénominateur nominal inclut les unités éligibles avec une position non callable. Le dénominateur callable conserve les états natifs `reference`, `variant` et `deletion`. Les dix dénominateurs sont non nuls.

{smd}

Sur les dix clés, **1 442 des 2 700 cellules sujet-position nominales** sont non callables (53,4 %). Ces effectifs cumulent des positions sur les mêmes sujets. Les écarts de proportion entre les deux vues vont de **1,7 à 26,7 points de pourcentage**, avec K fixe. À la position 1 du D-loop, **20/300 (6,7 %) → 20/60 (33,3 %)**. Pour m.16223C>G, K=79 compte 19 appels réconciliés du scénario D08 en plus des scénarios qui portent les événements qualifiés. Ce numérateur opérationnel de site et le dénominateur de récupération A260 portent sur des unités différentes. Les 19 appels hors membership A ne sont pas classés comme faux positifs. [Dénominateurs et partitions](denominateurs_sites.tsv) · [États sujet-position](appels_sujet_site.tsv)

{figure}
| Contraste | Sélection et appels | Dénominateur et proportion aux dix clés A/B |
| --- | --- | --- |
| M1 − M0 | Contrôle nucléaire avec nominal. Aucun changement de contributeur ou d’appel A/B. Dans C, 35 changements de statut, deux contributeurs en moins et garde fermée en natif. | ΔK=0, ΔD=0 et Δproportion=0 pour A/B. |
| M3 − M2 | Même contraste nucléaire avec callable. Les effets sur les portes sont identiques à M1 − M0. | ΔK=0, ΔD=0 et Δproportion=0 pour A/B. |
| M2 − M0 | Même sélection masquée et mêmes appels A/B. | Remplacement de D nominal par D callable. ΔK=0 et hausse de 1,7 à 26,7 points. |
| M3 − M1 | Même sélection native et mêmes appels A/B. | Mêmes écarts de dénominateur et proportion qu’en M2 − M0. |
| M3 − M0 | Synthèse descriptive. Appels A/B identiques et même récupération A260. | Mêmes écarts de proportion puisque la sélection A/B est identique. |

Les contrastes sujet-position sont limités à A/B. Les seuls NA structurels sont ceux du périmètre C, de la garde et des références partielles, détaillés dans le classeur. Les opérations locales prévues ont réussi. Aucun test statistique n’a été appliqué. [Table des contrastes](contrastes_sites.tsv)

## Final scientific claims for Article 2

- **Qualification nucléaire au cœur C.** Au niveau sujet-locus, l’accord de statut avec la politique de référence passe de 0/20 à 20/20 et de 0 % à 100 % à poids égal sur 12 blocs. L’appartenance au jeu mt reste identique. Le cœur comporte des blocs nucléaires sélectionnés et aucun éligible. Le résultat mesure l’attribution d’un motif d’exclusion dans ce périmètre.
- **Garde de contribution C.** Sur 51 reads, la politique native conserve 8 contributeurs contre 10 après masquage nucléaire, pour les mêmes 10 unités éligibles. Deux preuves `uncertain` créent des unités sans contributeur et ferment la garde. Leur appartenance de référence reste indéterminée. Le résultat documente la cohérence exigée entre les deux portes.
- **Conservation A/B.** Les mêmes 540/580 unités et 600/660 reads contribuent à une récupération de 260/260 SNV qualifiés dans les deux bras. Le contrôle nucléaire n’a changé aucun appel aux dix clés testées. Ces résultats se limitent aux loci configurés et aux événements qualifiés des données synthétiques.
- **Dénominateur callable A/B.** Sur 2 700 cellules sujet-position nominales aux dix clés, 1 258 sont callables. Le passage au dénominateur callable change les proportions de 1,7 à 26,7 points avec un K invariant. Il rend explicite le nombre d’unités réellement évaluables. Ces proportions sont descriptives de la construction synthétique.

Dans les périmètres évalués, l’apport mesuré du workflow intégré est l’attribution du signal nucléaire, l’application d’une garde individuelle de contribution et l’explicitation des dénominateurs observables, avec maintien des appels SNV A/B. Ces résultats ne quantifient ni une sensibilité générale aux NUMTs, ni une performance clinique, ni un effet sur les variants C v2.

Reproduction depuis la racine du dépôt, avec les archives en place et une destination neuve.

```bash
MPLCONFIGDIR=/tmp/idv2-f03-mpl python -B \\
  benchmark/reports/final_03_ablation/reproduce.py --output /tmp/ablation_f03_reproduction
```

**{SCOPE}**
'''


def configure_views(plan,sites):
    rows=[]
    for m,opt in plan['configurations'].items():
        mode='nom' if opt['denominator']=='nominal' else 'call'
        for s in sites:
            if s['bras_nucleaire']!=opt['nuclear']: continue
            rows.append(dict(configuration=m,denominateur=opt['denominator'],locus=s['locus'],
                             reference_position=s['reference_position'],REF=s['REF'],ALT=s['ALT'],
                             K=s.get('K'),D=s.get('D_'+mode),proportion=s.get('proportion_'+mode),
                             sha_appels=s.get('appel_sha256'),garde=s['garde_caller']))
    assert len(rows)==40
    return rows


def trace(plan,replay):
    s=plan['sources']; base=Path(s['AB_common']['circular_directory'])
    sources=[*(DESIGN/name for name in DESIGN_INPUTS),HERE/'reproduce.py',HERE/'ablate_policy.R',base/s['AB_common']['lock'],
             Path('benchmark/kaggle_identity/archived_nuclear_v1/provenance.json'),Path(s['A']['truth']),Path(s['B']['membership']),
             Path(s['C']['native_seal']),Path(s['C']['reference_freeze']),Path(s['C']['decision_reference']),
             BENCH/'scripts/evaluate_synthetic_level_a.py',BENCH/'scripts/identity_numt_v2_evaluation/analyze.py',
             Path('R/alignment.R'),Path('R/analytical_eligibility.R'),Path('R/variant_calling.R'),
             Path('bin/define_analytical_set.R'),Path('bin/call_variants.R')]
    sources.extend(Path(plan['parameters'][k]) for k in ('mt_reference','target_intervals','eligibility','caller'))
    t=[dict(element=str(p),valeur=digest(p),type='SHA256') for p in sources]
    for k,v in {
        'Statut':SCOPE,'R':'4.5.1','dplyr':'1.1.4','Kaggle A/B':'Archive v1, PAF mt canonique corrigé, projection via CIGAR',
        'Kaggle C':'Kaggle CPU Identity/NUMT evaluation, version 2','Relance alignements':'Aucune',
        'Projection contrôlée reads':replay[0],'Projection contrôlée positions':replay[1],
        'GATE':'Le bras natif C concorde pour les 51 statuts et motifs de F01.',
        'Masquage':'Deux parseurs reçoivent une vue nucléaire typée sans ligne. Le code natif recalcule la complexité mt.',
        'Appels':'Une réconciliation par bras nucléaire, K constant aux deux vues. Appels unitaires archivés par bras.',
        'Taux':'Fractions entre 0 et 1. Un blanc indique NA ou une cellule hors périmètre, un zéro représente un effectif observé.',
    }.items():
        t.append(dict(element=k,valeur=v,type='métadonnée'))
    return t


def build(destination):
    plan=contract()
    with TemporaryDirectory(prefix='f03-replay-') as temp:
        work=Path(temp); ctx=prepare(plan,work); native_out=native(HERE/'ablate_policy.R',plan,ctx[0],work)
        replay=compare_replay(ctx[-1],native_out/'AB_replay.tsv')
        units,reads,guards=pair_results(native_out,ctx)
        A,B=ab_membership(ctx,reads,plan)
        sites,contrasts,calls=site_results(native_out,ctx[9],guards)
    panels,blocks,weighted,transitions=summaries(units,reads)
    aps,bps=score_ab(A,B)
    v=configure_views(plan,sites)
    ab=[r for r in units if r['univers']=='AB']; c=[r for r in units if r['univers']=='C']
    partial=[r for r in c if r['ref_statut_classe']=='PARTIALLY_ADJUDICABLE']
    assert len(partial)==5 and sum(r['ref_appartenance'] is None for r in partial)==2
    inventory=[dict(read_id=id,sujet=r['candidate_subject_id'],locus=r['locus'],L=int(r['trimmed_length']),
                    scenario=ctx[1][id]['scenario'],provenance=ctx[1][id]['true_source_origin'],scope_eligibilite=id in ctx[3])
               for id,r in ctx[2].items()]
    guard_info=[{**g,'traitement_site':('calculé' if g['guard']=='pass' else 'indisponible_garde') if g['cohort']=='AB' else 'hors_perimetre_C',
                 'echecs_execution':0} for g in guards]
    absence=[dict(cohort='C',arm='on',issue='garde_native',unites_orphelines=[r['sujet'] for r in c if r['orphelin_on']],
                  resultat_indisponible='Appels et proportions après garde',base='Deux unités restent éligibles avec preuve read uncertain'),
             dict(cohort='C',arm='off/on',issue='scope_F02',unites_orphelines=[],resultat_indisponible='Vérité et performance SNV',
                  base='Référence Identity et décisionnelle uniquement'),
             dict(cohort='C',arm='off/on',issue='indetermination_reference',unites_orphelines=[],resultat_indisponible='5 statuts détaillés et 2 appartenances uniques',
                  base='Classes admissibles et ensembles de décisions F01 conservés')]
    configs=[dict(configuration=m,**r,porte_read='mt + sujet-locus éligible') for m,r in plan['configurations'].items()]
    machine={'inventaire_ab.tsv':inventory,'selection_ab.tsv':ab,'selection_c.tsv':c,'contribution_reads.tsv':reads,
             'blocs_c.tsv':blocks,'transitions.tsv':transitions,'a260.tsv':A,'b701.tsv':B,
             'denominateurs_sites.tsv':sites,'proportions_M0_M3.tsv':v,'contrastes_sites.tsv':contrasts,
             'appels_sujet_site.tsv':calls,'gardes_et_na.tsv':guard_info+absence}
    books={'Configurations':configs,'Sélection AB':ab,'Sélection C':c,'Références partielles C':partial,
           'Blocs C':blocks,'Pondération cœur C':[weighted],'Panneaux et loci':panels,'Transitions':transitions,
           'Contribution reads':reads,'A260':A,'Synthèse A260':aps,'B701':B,'Synthèse B701':bps,
           'Dénominateurs':sites,'Proportions M0–M3':v,'Contrastes':contrasts,'Gardes':guard_info,
           'Échecs et NA':absence,'Traçabilité':trace(plan,replay)}
    names=(*machine,'ABLATION_FINAL_REPORT.md','ABLATION_FINAL_RESULTS.xlsx','figures')
    destination.mkdir(parents=True,exist_ok=True)
    assert not any((destination/n).exists() for n in names), 'Choisir une destination sans résultats F03 existants'
    with TemporaryDirectory(dir=destination,prefix='.publish-f03-') as temp:
        work=Path(temp)
        for filename,table in machine.items(): write_tsv(work/filename,table)
        fig=make_figure(work,sites,contrasts)
        (work/'ABLATION_FINAL_REPORT.md').write_text(report(
            (panels,blocks,weighted,transitions,aps,bps,sites,contrasts,guards,units,reads,calls),replay,fig))
        workbook(work/'ABLATION_FINAL_RESULTS.xlsx',books)
        for p in work.iterdir():
            if p.is_file(): os.link(p,destination/p.name)
        if fig: (work/'figures').rename(destination/'figures')
    print(SCOPE)


if __name__=='__main__':
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--output',type=Path,required=True)
    build(arg.parse_args().output)
