"""Protocol-bound external execution. Default action plans; full execution is explicit."""
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from functools import lru_cache

sys.dont_write_bytecode = True
import coordinate_adapters as adapters

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'benchmark/comparative'
RUNTIME = BASE / 'runtime'
# Exact reviewed lock (separate constant avoids accepting a changed sidecar).
PROTOCOL_SHA = '891374a9208261c7a12d142de3887d9e08456a53cc8b5b8b7a4ab76c01876b3a'
TOOLS = ('heteroplasmy screening module', 'Tracy')
PILOT = {'Castillo': ('UC-1-F.ab1', 'a1-1-F.ab1'),
         'PHFinder': ('MN001/5092_6.ab1', 'MN004/5145_36.ab1')}
PLAN_FIELDS = ['dataset','tool','trace_key','input_path','input_sha256','reference','reference_sha256',
               'condition_or_sample_key','planned_output_dir','protocol_version','protocol_sha256']
FIELDS = ['dataset','tool','trace_key','sample_or_condition_key','native_status','input_accepted',
          'trace_analysed','target_region_evaluable','target_site_evaluable','published_event_evaluable',
          'reference_position','expected_ref','expected_alt','native_observable','event_detected',
          'expected_allele_compatible','strand','execution_failure','failure_reason','wall_seconds',
          'max_rss_kb','native_genotypes','genotype_heterozygous','stratum']
ENVIRONMENT = {'visible_cpu_count': os.cpu_count(), 'cpu_model': 'UNKNOWN', 'gpu_used': False,
               'network_used_during_execution': False, 'manual_intervention': 'none during trace execution'}
if Path('/proc/cpuinfo').exists():
    ENVIRONMENT['cpu_model'] = next((x.split(':',1)[1].strip() for x in Path('/proc/cpuinfo').read_text().splitlines()
                                     if x.startswith('model name')), 'UNKNOWN')


class OutputInvalid(ValueError):
    pass


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''): h.update(block)
    return h.hexdigest()


def read_tsv(path):
    return list(csv.DictReader(Path(path).read_text().splitlines(), delimiter='\t'))


def scalar(x):
    if x is None: return 'NA'
    if type(x) is bool: return 'TRUE' if x else 'FALSE'
    return x


def write_tsv(path, rows, fields=None):
    rows = list(rows)
    with Path(path).open('x', newline='') as stream:
        w = csv.DictWriter(stream, fieldnames=fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        for row in rows: w.writerow({k: scalar(row.get(k)) for k in w.fieldnames})


def write_json(path, value):
    with Path(path).open('x') as stream: json.dump(value, stream, indent=2, sort_keys=True); stream.write('\n')


def checked_path(relative, allow_external=False):
    p = Path(relative)
    if p.is_absolute() and not allow_external: raise ValueError('Absolute path is not an authorized repository input')
    if '..' in p.parts: raise ValueError('Traversal rejected')
    p = p if p.is_absolute() else ROOT/p
    for parent in (p, *p.parents):
        if parent.is_symlink(): raise ValueError('Symlink rejected')
    if not allow_external: p.resolve().relative_to(ROOT)
    return p


def validate_protocol():
    if sha(BASE/'comparative_protocol.yml') != PROTOCOL_SHA: raise ValueError('Protocol hash mismatch')
    if (BASE/'comparative_protocol.yml.sha256').read_text().split()[0] != PROTOCOL_SHA:
        raise ValueError('Protocol sidecar mismatch')
    p = json.loads((BASE/'comparative_protocol.yml').read_text())
    if p['protocol_version'] != '1.0.1': raise ValueError('Protocol version mismatch')
    for name, expected in p['identities'].items():
        if sha(checked_path(name)) != expected: raise ValueError('Locked protocol dependency mismatch: '+name)
    rows = read_tsv(BASE/'dataset_identity.tsv')
    if len(rows) != 291 or len({r['path'] for r in rows}) != 291: raise ValueError('Invalid input census')
    for row in rows:
        if not row['path'].startswith('benchmark/external/'): raise ValueError('Non-external input')
        path = checked_path(row['path'])
        if sha(path) != row['sha256'] or path.stat().st_size != int(row['size_bytes']):
            raise ValueError('Input identity mismatch')
    return p


def validate_execution_identity():
    for row in read_tsv(BASE/'execution_identity.tsv'):
        path=checked_path(row['path'],allow_external=row['path'].startswith('/'))
        if row['sha256']=='ABSENT':
            if path.exists(): raise ValueError('Historical absence changed; review required')
        elif not path.is_file() or sha(path)!=row['sha256']:
            raise ValueError('Execution dependency mismatch: '+row['path'])


def require_committed_delivery():
    paths=['comparative_protocol.yml','comparative_protocol.yml.sha256','coordinate_adapters.py',
           'dataset_identity.tsv','full_benchmark_admission.tsv','execution.py','module_trace_worker.R',
           'execution_identity.tsv','test_execution.py','full_run_plan.tsv','full_command_manifest.tsv']
    for name in paths:
        relative='benchmark/comparative/'+name
        result=subprocess.run(['git','show','HEAD:'+relative],cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if result.returncode or hashlib.sha256(result.stdout).hexdigest()!=sha(BASE/name):
            raise ValueError('Full execution blocked: reviewed delivery must be committed and unchanged: '+relative)


@lru_cache(maxsize=1)
def metadata():
    design=read_tsv(ROOT/'benchmark/external/castillo/castillo_experimental_design.tsv')
    castle={r['ab1_filename']:r for r in design}
    whale={(r['sample_id']+'/'+r['ab1_filename']):r for r in read_tsv(ROOT/'benchmark/external/phfinder/metadata/sample_read_map.tsv')}
    locked={r['sample_id'] for r in read_tsv(ROOT/'benchmark/external/phfinder/splits/locked_test_samples.tsv')}
    return castle,whale,locked


def make_plan(run_id='full_v1_0_1'):
    safe_run_id(run_id)
    p=validate_protocol()
    admitted={(r['dataset'],r['tool']) for r in read_tsv(BASE/'full_benchmark_admission.tsv') if r['full_run_admitted']=='TRUE'}
    expected={(ds,t) for ds in ('Castillo','PHFinder') for t in TOOLS}
    if admitted != expected: raise ValueError('Admission set differs')
    castle,whale,_=metadata()
    plan=[]
    for r in read_tsv(BASE/'dataset_identity.tsv'):
        ds=r['dataset']; path=Path(r['path'])
        if ds=='Castillo':
            key=path.name; owner=castle[key]['condition_id']; ref='assets/reference/NC_012920.1.fasta'
        elif ds=='PHFinder':
            key='/'.join(path.parts[-2:]); owner=whale[key]['sample_id']; ref='benchmark/external/phfinder/reference/NC_006927.1.fasta'
        else: raise ValueError('Unknown dataset')
        for tool in TOOLS:
            arm=ds.lower()+'_'+('module' if tool==TOOLS[0] else 'tracy')
            token=hashlib.sha256(key.encode()).hexdigest()[:20]
            out=f'benchmark/comparative/runtime/{run_id}/{arm}/{token}'
            plan.append(dict(zip(PLAN_FIELDS,[ds,tool,key,str(path),r['sha256'],ref,p['identities'][ref],owner,out,'1.0.1',PROTOCOL_SHA])))
    counts={(ds,t):sum(r['dataset']==ds and r['tool']==t for r in plan) for ds,t in admitted}
    if any(n != (102 if ds=='Castillo' else 189) for (ds,_),n in counts.items()): raise ValueError('Unexpected plan counts')
    if len({r['planned_output_dir'] for r in plan})!=582: raise ValueError('Output collision')
    return plan


def safe_run_id(run_id):
    if not re.fullmatch(r'[a-z][a-z0-9_]{2,70}',run_id): raise ValueError('Invalid fresh run identifier')


def native_commands(row):
    out=ROOT/row['planned_output_dir']; native=out/'native'
    if row['tool']==TOOLS[0]:
        return [('module',['/usr/bin/apptainer','exec','--cleanenv','--no-home','--bind',str(ROOT)+':'+str(ROOT),
                          '--bind','/usr/bin/time:/usr/bin/time:ro',
                          str(ROOT/'mtdna-sanger.sif'),'Rscript',str(BASE/'module_trace_worker.R'),str(out/'job.tsv')])]
    if row['tool']!='Tracy': raise ValueError('Held comparator cannot execute')
    binary=str(BASE/'runtime/tracy'); ref=str(ROOT/row['reference']); trace=str(ROOT/row['input_path'])
    return [('align',[binary,'align','-r',ref,'-o',str(native/'align'),trace]),
            ('decompose',[binary,'decompose','-r',ref,'-v','-o',str(native/'decompose'),trace]),
            ('bcf_decode',['/usr/bin/bcftools','view','--no-version','-Ov',str(native/'decompose.bcf')])]


def command_manifest(plan):
    records=[]
    for r in plan:
        commands=native_commands(r)
        if r['dataset']=='Castillo' and r['tool']==TOOLS[0]:
            commands += [('alignment_nested',['minimap2','-x','sr','-c','--cs=short','--secondary=yes','-N','20',
                           str(ROOT/r['reference']),str(ROOT/r['planned_output_dir']/'native/called_bases.fasta')])]
        for phase,cmd in commands:
            records.append(dict(dataset=r['dataset'],tool=r['tool'],trace_key=r['trace_key'],phase=phase,
                                cwd=str(ROOT),argv_json=json.dumps(cmd,separators=(',',':')),
                                output_dir=r['planned_output_dir'],protocol_sha256=PROTOCOL_SHA))
    return records


def measure(phase, command, native):
    timing=native/(phase+'.time.tsv')
    stdout=native/('variants.vcf' if phase=='bcf_decode' else phase+'.stdout.log')
    started=time.monotonic()
    with stdout.open('x') as out, (native/(phase+'.stderr.log')).open('x') as err:
        result=subprocess.run(['/usr/bin/time','-f','%e\t%M','-o',str(timing)]+command,
                              cwd=ROOT,stdout=out,stderr=err,check=False)
    last=timing.read_text().splitlines()[-1].split('\t')
    record=dict(phase=phase,argv=command,exit_code=result.returncode,wall_seconds=float(last[0]),
                max_rss_kb=int(last[1]),orchestration_wall_seconds=round(time.monotonic()-started,6),
                execution_environment='mtdna-sanger.sif' if phase=='module' else 'host binary',**ENVIRONMENT)
    write_json(native/(phase+'.process.json'),record)
    return record


def boolean(value):
    if value in (True,'TRUE'): return True
    if value in (False,'FALSE'): return False
    raise OutputInvalid('Native boolean missing or invalid')


def parse_vcf(path, expected, header, sequence):
    lines=Path(path).read_text().splitlines()
    if not any(s.startswith('##fileformat=VCF') for s in lines) or not any(s.startswith('#CHROM\t') for s in lines):
        raise OutputInvalid('VCF header missing; absence is not a negative')
    calls={}
    seen={}
    for line in lines:
        if not line or line.startswith('#'): continue
        fields=line.split('\t')
        if len(fields)<10: raise OutputInvalid('Malformed native VCF')
        adapters.accession(fields[0],expected,header)
        pos=int(fields[1]); ref=fields[3]
        if pos<1 or sequence[pos-1:pos-1+len(ref)]!=ref: raise OutputInvalid('Native REF mismatch')
        fmt=dict(zip(fields[8].split(':'),fields[9].split(':')))
        gt=fmt.get('GT','NA')
        for alt in fields[4].split(','):
            key=(pos,ref,alt)
            signature=(fields[6],gt)
            if key in seen and seen[key]!=signature: raise OutputInvalid('Conflicting duplicate calls')
            seen[key]=signature
            if fields[6]!='PASS' or len(ref)!=1 or ref not in 'ACGT' or len(alt)!=1 or alt not in 'ACGT' or alt==ref: continue
            item=(ref,alt,gt)
            if item not in calls.setdefault(pos,[]): calls[pos].append(item)
    return calls


def row_template(row, times):
    _,_,locked=metadata()
    return dict(dataset=row['dataset'],tool=row['tool'],trace_key=row['trace_key'],
                sample_or_condition_key=row['condition_or_sample_key'],
                wall_seconds=round(sum(x['wall_seconds'] for x in times if 'nested_in' not in x),6),
                max_rss_kb=max((x['max_rss_kb'] for x in times),default=None),
                stratum=('locked_test' if row['condition_or_sample_key'] in locked else 'outside_locked_test')
                        if row['dataset']=='PHFinder' else 'treated' if row['condition_or_sample_key'] not in ('UC','SC') else 'control')


def expected_positions(row):
    if row['dataset']=='Castillo': return set(adapters.TARGETS)
    events=adapters.published_events(ROOT/'benchmark/external/phfinder/raw/supplementary/List_HP.csv')
    return {p for s,t,p in events if s+'/'+t==row['trace_key']}


def failure_rows(row, status, reason, times, accepted=None):
    if status not in ('INPUT_REJECTED','EXECUTION_FAILED','OUTPUT_INVALID','NOT_EVALUABLE'): raise ValueError('Bad failure status')
    observables=['module_candidate','module_high_confidence'] if row['tool']==TOOLS[0] else ['Tracy_BCF_PASS_SNV']
    result=[]
    for observable in observables:
        for pos in sorted(expected_positions(row)) or [None]:
            ref,alt=adapters.TARGETS.get(pos,(None,None)) if row['dataset']=='Castillo' else (None,None)
            result.append(dict(row_template(row,times),native_status=status,input_accepted=accepted,trace_analysed=False,
              target_region_evaluable=False if row['dataset']=='Castillo' else None,
              target_site_evaluable=False if row['dataset']=='Castillo' else None,
              published_event_evaluable=False if row['dataset']=='PHFinder' and pos else None,
              reference_position=pos,expected_ref=ref,expected_alt=alt,native_observable=observable,event_detected=None,
              expected_allele_compatible=None,strand=None,execution_failure=status in ('EXECUTION_FAILED','OUTPUT_INVALID'),
              failure_reason=reason,native_genotypes=None,genotype_heterozygous=None))
    return result


def normalized(row, native, times):
    expected=expected_positions(row)
    header,reference=adapters.reference(ROOT/row['reference'])
    acc='NC_012920.1' if row['dataset']=='Castillo' else 'NC_006927.1'
    module=row['tool']==TOOLS[0]
    events={}; calls={}
    if module:
        status=read_tsv(native/'worker_status.tsv')
        if len(status)!=1: raise OutputInvalid('Missing native trace status')
        accepted=boolean(status[0]['input_accepted'])
        if not boolean(status[0]['trace_analysed']):
            return failure_rows(row,status[0]['native_status'],status[0]['failure_reason'],times,accepted)
        strand=status[0]['strand']
        for event in read_tsv(native/'events.tsv'):
            pos=int(event['reference_position'])
            if pos in events: raise OutputInvalid('Duplicate module projection')
            for field in ('callable','candidate','high_confidence'): boolean(event[field])
            events[pos]=event
        if not events: raise OutputInvalid('Missing native events')
        covered={p for p,e in events.items() if boolean(e['callable'])}
        positions=set(events)|expected
        observables=['module_candidate','module_high_confidence']
    else:
        obj=json.loads((native/'decompose.json').read_text())
        if not obj['basecalls']: raise OutputInvalid('No accepted native basecalls')
        cover=[adapters.tracy_covered_positions(obj,a,reference,acc,header) for a in (1,2)]
        if obj['ref1forward']!=obj['ref2forward']: raise OutputInvalid('Native allele strands disagree')
        strand='+' if obj['ref1forward']==1 else '-'
        covered=cover[0]&cover[1]
        calls=parse_vcf(native/'variants.vcf',acc,header,reference)
        positions=cover[0]|cover[1]|expected|set(calls)
        observables=['Tracy_BCF_PASS_SNV']
    if row['dataset']=='PHFinder': positions={p for p in positions if 15540<=p<=15815}|expected
    region=all(p in covered for p in adapters.TARGETS) if row['dataset']=='Castillo' else None
    result=[]
    for obs in observables:
        for pos in sorted(positions):
            evaluable=pos in covered and (row['dataset']=='Castillo' or 15540<=pos<=15815)
            ref,alt=adapters.TARGETS.get(pos,(None,None)) if row['dataset']=='Castillo' else (None,None)
            compatible=None; gts=None; het=None
            if module:
                event=events.get(pos,{})
                detected=boolean(event['candidate' if obs=='module_candidate' else 'high_confidence']) if evaluable else None
                if evaluable and alt:
                    try: pair={adapters.plus_base(event[b],strand) for b in ('major_base','minor_base')}
                    except ValueError as exc: raise OutputInvalid('Invalid module allele orientation') from exc
                    compatible=detected and pair=={ref,alt}
            else:
                detected=bool(calls.get(pos)) if evaluable else None
                if evaluable and alt: compatible=any((r,a)==(ref,alt) for r,a,_ in calls.get(pos,[]))
                if calls.get(pos):
                    gts=';'.join(sorted({g for _,_,g in calls[pos]}))
                    het=any(len(set(g.replace('|','/').split('/')))==2 and '.' not in g for _,_,g in calls[pos])
            result.append(dict(row_template(row,times),native_status='NOT_EVALUABLE' if not evaluable else 'EVALUABLE_EVENT' if detected else 'EVALUABLE_NO_EVENT',
              input_accepted=True,trace_analysed=True,target_region_evaluable=region,
              target_site_evaluable=evaluable if row['dataset']=='Castillo' and pos in expected else None,
              published_event_evaluable=evaluable if row['dataset']=='PHFinder' and pos in expected else None,
              reference_position=pos,expected_ref=ref,expected_alt=alt,native_observable=obs,event_detected=detected,
              expected_allele_compatible=compatible,strand=strand,execution_failure=False,
              failure_reason=None if evaluable else 'native_site_not_evaluable',native_genotypes=gts,genotype_heterozygous=het))
    if not result: return failure_rows(row,'NOT_EVALUABLE','no_native_reporting_positions',times,True)
    return result


def job_for_module(row, native):
    castle,_,_=metadata()
    inv=read_tsv(ROOT/'benchmark/external/castillo/castillo_ab1_inventory.tsv')
    indices={r['filename']:i+1 for i,r in enumerate(inv)}
    filename=Path(row['input_path']).name
    d=castle[filename] if row['dataset']=='Castillo' else {}
    return dict(root=str(ROOT),dataset=row['dataset'],input_path=str(ROOT/row['input_path']),
                input_sha256=row['input_sha256'],reference=str(ROOT/row['reference']),reference_sha256=row['reference_sha256'],
                output_dir=str(native),filename=filename,key=row['condition_or_sample_key'],
                replicate=d.get('replicate','NA'),condition_family=d.get('condition_family','NA'),
                query_id=f'CASTILLO_Q{indices[filename]:03d}' if d else 'NA')


def execute_one(row):
    if (row['dataset'],row['tool']) not in {(d,t) for d in PILOT for t in TOOLS}: raise ValueError('Arm not admitted')
    if sha(BASE/'comparative_protocol.yml')!=PROTOCOL_SHA: raise ValueError('Protocol changed')
    locked=json.loads((BASE/'comparative_protocol.yml').read_text())['identities']
    for name,digest in locked.items():
        if name.startswith('R/') or name in ('benchmark/config/heteroplasmy_screen_frozen_v3.yml','benchmark/comparative/runtime/tracy','benchmark/comparative/coordinate_adapters.py'):
            if sha(checked_path(name))!=digest: raise ValueError('Locked source/tool changed')
    validate_execution_identity()
    path=checked_path(row['input_path'])
    if not row['input_path'].startswith('benchmark/external/') or sha(path)!=row['input_sha256']:
        raise ValueError('INPUT_REJECTED: input lock failed before invocation')
    if sha(checked_path(row['reference']))!=row['reference_sha256']: raise ValueError('Reference mismatch')
    out=checked_path(row['planned_output_dir']); out.relative_to(RUNTIME)
    out.mkdir(parents=True,exist_ok=False)
    native=out/'native'; native.mkdir()
    normal=out/'normalized'; normal.mkdir()
    if row['tool']==TOOLS[0]: write_tsv(out/'job.tsv',[job_for_module(row,native)])
    times=[]
    try:
        for phase,cmd in native_commands(row):
            record=measure(phase,cmd,native);times.append(record)
            if phase=='module' and (native/'alignment.time.tsv').exists():
                last=(native/'alignment.time.tsv').read_text().splitlines()[-1].split('\t')
                nested=dict(phase='alignment_nested',nested_in='module',wall_seconds=float(last[0]),max_rss_kb=int(last[1]),
                            exit_code=int(read_tsv(native/'alignment.exit.tsv')[0]['exit_code']),
                            argv=(native/'alignment.command.tsv').read_text().strip().split('\t'),
                            execution_environment='mtdna-sanger.sif: minimap2',**ENVIRONMENT)
                write_json(native/'alignment.process.json',nested);times.append(nested)
            if record['exit_code']:
                if row['tool']==TOOLS[0] and (native/'worker_status.tsv').is_file():
                    rows=normalized(row,native,times)
                else: rows=failure_rows(row,'EXECUTION_FAILED','Native process nonzero: '+phase,times)
                break
        else: rows=normalized(row,native,times)
    except (ValueError,KeyError,FileNotFoundError,csv.Error) as exc:
        rows=failure_rows(row,'OUTPUT_INVALID',str(exc),times)
    write_tsv(normal/'technical.tsv',rows,FIELDS)
    write_json(out/'attempt.json',dict(plan=row,processes=times,rows=len(rows),
                                     failure=any(r['execution_failure'] for r in rows)))
    return rows


# Four explicit admitted entry points; no generic held-tool dispatch.
def module_castillo(row):
    if (row['dataset'],row['tool'])!=('Castillo',TOOLS[0]): raise ValueError('Wrong wrapper')
    return execute_one(row)


def tracy_castillo(row):
    if (row['dataset'],row['tool'])!=('Castillo','Tracy'): raise ValueError('Wrong wrapper')
    return execute_one(row)


def module_phfinder(row):
    if (row['dataset'],row['tool'])!=('PHFinder',TOOLS[0]): raise ValueError('Wrong wrapper')
    return execute_one(row)


def tracy_phfinder(row):
    if (row['dataset'],row['tool'])!=('PHFinder','Tracy'): raise ValueError('Wrong wrapper')
    return execute_one(row)


def aggregate(rows):
    """Boolean technical aggregations; no performance fractions or truth claims."""
    castle,_,_=metadata(); output=[]
    truth={(s+'/'+t,p) for s,t,p in adapters.published_events(ROOT/'benchmark/external/phfinder/raw/supplementary/List_HP.csv')}
    groups={ (r['dataset'],r['tool'],r['sample_or_condition_key'],r['native_observable']) for r in rows }
    for ds,tool,key,obs in sorted(groups):
        group=[r for r in rows if (r['dataset'],r['tool'],r['sample_or_condition_key'],r['native_observable'])==(ds,tool,key,obs)]
        if ds=='Castillo':
            traces=sorted((int(d['replicate']),t) for t,d in castle.items() if d['condition_id']==key)
            index={(r['trace_key'],r['reference_position']):r for r in group}
            if len(index)!=len(group): raise OutputInvalid('Duplicate normalized endpoint')
            ev=[[index.get((t,p),{}).get('target_site_evaluable') is True for p in adapters.TARGETS] for _,t in traces]
            calls=[[index.get((t,p),{}).get('event_detected') is True for p in adapters.TARGETS] for _,t in traces]
            compatible=[[index.get((t,p),{}).get('expected_allele_compatible') is True for p in adapters.TARGETS] for _,t in traces]
            state=adapters.condition_status(ev,calls)
            output.append(dict(dataset=ds,tool=tool,key=key,observable=obs,endpoint='condition_target_region',
                               reference_position=None,state=state,stratum=group[0]['stratum']))
            for col,pos in enumerate(adapters.TARGETS):
                state='NOT_EVALUABLE' if not all(x for a in ev for x in a) else 'RECOVERED' if sum(a[col] for a in calls)>=2 else 'NOT_RECOVERED'
                output.append(dict(dataset=ds,tool=tool,key=key,observable=obs,endpoint='condition_target_site',reference_position=pos,state=state,stratum=group[0]['stratum']))
                state='NOT_EVALUABLE' if not all(x for a in ev for x in a) else 'RECOVERED' if sum(a[col] for a in compatible)>=2 else 'NOT_RECOVERED'
                output.append(dict(dataset=ds,tool=tool,key=key,observable=obs,endpoint='condition_target_allele',reference_position=pos,state=state,stratum=group[0]['stratum']))
        else:
            listed=[r for r in group if r['published_event_evaluable'] is not None]
            if any((r['trace_key'],r['reference_position']) not in truth for r in listed):
                raise OutputInvalid('Unlisted trace-event cannot enter published-event aggregation')
            for pos in sorted({r['reference_position'] for r in listed if r['reference_position'] is not None}):
                valid=[r for r in listed if r['reference_position']==pos and r['published_event_evaluable'] is True]
                state='NOT_EVALUABLE' if not valid else 'RECOVERED' if any(r['event_detected'] is True for r in valid) else 'NOT_RECOVERED'
                output.append(dict(dataset=ds,tool=tool,key=key,observable=obs,endpoint='sample_position',reference_position=pos,state=state,stratum=group[0]['stratum']))
            if listed:
                valid=[r for r in listed if r['published_event_evaluable'] is True]
                state='NOT_EVALUABLE' if not valid else 'RECOVERED' if any(r['event_detected'] is True for r in valid) else 'NOT_RECOVERED'
                output.append(dict(dataset=ds,tool=tool,key=key,observable=obs,endpoint='sample_any_event',reference_position=None,state=state,stratum=group[0]['stratum']))
    return output


def execute_plan(plan, run_id, pilot):
    safe_run_id(run_id); validate_protocol();validate_execution_identity()
    if not pilot: require_committed_delivery()
    if pilot and not run_id.startswith('pilot_'): raise ValueError('Pilot namespace must start pilot_')
    if not pilot and not run_id.startswith('full_'): raise ValueError('Full namespace must start full_')
    dest=checked_path('benchmark/comparative/runtime/'+run_id)
    if dest.exists(): raise FileExistsError('Run namespace already exists; provide a fresh identifier')
    if pilot:
        plan=[r for r in plan if r['trace_key'] in PILOT[r['dataset']]]
        if len(plan)!=8 or any(len({r['trace_key'] for r in plan if r['dataset']==d})>3 for d in PILOT):
            raise ValueError('Pilot size guard')
    dest.mkdir(parents=False,exist_ok=False)
    write_json(dest/'run.json',dict(protocol_sha256=PROTOCOL_SHA,pilot=pilot,attempts=len(plan),environment=ENVIRONMENT))
    write_tsv(dest/'planned.tsv',plan,PLAN_FIELDS)
    dispatch={('Castillo',TOOLS[0]):module_castillo,('Castillo','Tracy'):tracy_castillo,
              ('PHFinder',TOOLS[0]):module_phfinder,('PHFinder','Tracy'):tracy_phfinder}
    rows=[]
    for row in plan:
        print('Running',row['dataset'],row['tool'],row['trace_key'],flush=True)
        result=dispatch[(row['dataset'],row['tool'])](row); rows.extend(result)
        print('Routing status:', 'FAIL' if any(r['execution_failure'] for r in result) else 'OK',flush=True)
    write_tsv(dest/'technical.tsv',rows,FIELDS)
    if not pilot: write_tsv(dest/'aggregations.tsv',aggregate(rows))
    write_json(dest/'completion.json',dict(attempts=len(plan),full_run=not pilot,
              execution_failure=any(r['execution_failure'] for r in rows),pilot_metrics_computed=False))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['plan','pilot','run-full'])
    parser.add_argument('--run-id')
    parser.add_argument('--acknowledge-full-protocol')
    args=parser.parse_args()
    if args.action=='plan':
        if args.run_id: parser.error('Committed plan uses fixed full_v1_0_1 namespace')
        plan=make_plan()
        write_tsv(BASE/'full_run_plan.tsv',plan,PLAN_FIELDS)
        write_tsv(BASE/'full_command_manifest.tsv',command_manifest(plan))
        print('Plan only:',len(plan),'trace/tool attempts; no execution')
        return
    if not args.run_id: parser.error('Explicit fresh --run-id required')
    if args.action=='run-full' and args.acknowledge_full_protocol!=PROTOCOL_SHA:
        parser.error('Full execution requires explicit acknowledgment of the locked SHA')
    if args.action=='run-full': require_committed_delivery()
    plan=make_plan(args.run_id)
    execute_plan(plan,args.run_id,pilot=args.action=='pilot')


if __name__=='__main__': main()
