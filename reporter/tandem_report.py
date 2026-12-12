# SPDX-License-Identifier: MIT OR Apache-2.0
# Copyright (c) 2026 TANDEM contributors; upstream notices retained.
"""TANDEM observed-data reporter. No engine dispatch, estimation or truth reader."""
import argparse
import csv
import hashlib
import html
import io
import json
import math
import platform
import re
import sys
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'vendor'))
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError
import gemini_semantics
VERSION = 'tandem-report-1'
GRAPE = 'pair_id first_target second_target fc_obs fc_exp initial_GI_raw GI_raw dLFC std GI_Zscore Pval_synth Padj_synth Pval_supp Padj_supp'.split()
STATES = {'OBSERVED','MISSING','CENSORED','FILTERED','REMOVED','NONCONVERGED','FORCED','UNAVAILABLE','UNIDENTIFIABLE','INVALID','NOT_ASSESSED','NOT_REQUESTED','FAILED','MASKED'}
NOTICE = 'DESCRIPTIVE ONLY | Temporal estimator EXPERIMENTAL_DISABLED_BY_DEFAULT | P01/P02 BLOCKED | warnings not calibrated'
NUMERIC_TOKEN = re.compile(r'[+-]?(?:(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?|inf(?:inity)?|s?nan\d*)', re.IGNORECASE)

def need(ok, msg):
    if not ok: raise ValueError(msg)

def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dumps(x): return json.dumps(x, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False) + '\n'
def finite(x): return type(x) in (float, int) and math.isfinite(x)
def unique(xs, msg): need(len(xs) == len(set(xs)), msg)
def keys(x, required, optional=()):
    need(isinstance(x, dict), 'object required')
    need(set(required) <= set(x) <= set(required) | set(optional), 'unknown or missing keys: '+str(set(x)^set(required)))
def text(x): need(isinstance(x,str) and x.strip() and not any(c in x for c in '\t\r\n'), 'nonempty single-line text required')
def pairs(items):
    d = {}
    for k,v in items:
        need(k not in d, 'duplicate JSON key '+k); d[k]=v
    return d

def parse_json(data):
    def bad(v): raise ValueError('invalid JSON number '+v)
    x=json.loads(data.decode('utf-8'), object_pairs_hook=pairs, parse_constant=bad)
    gemini_semantics.reject_nonfinite_tree(x)
    return x

def load(p):
    return parse_json(Path(p).read_bytes())

def tsv(data):
    with io.StringIO(data.decode('utf-8'), newline='') as f:
        r=csv.DictReader(f, delimiter='\t'); names=r.fieldnames
        need(names and len(names)==len(set(names)), 'duplicate/missing table header')
        rows=list(r)
        need(all(None not in row and None not in row.values() for row in rows), 'ragged table')
        return names,rows

def write_tsv(p, rows, fields):
    s=io.StringIO(newline=''); w=csv.DictWriter(s, fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
    for row in rows:
        w.writerow({k:('null' if row[k] is None else dumps(row[k]).strip() if isinstance(row[k],(list,dict)) else row[k]) for k in fields})
    p.write_text(s.getvalue())

def check_baseline(method, samples, endpoints, native):
    # The baseline field in record() is the union over the displayed endpoints.
    declared = {samples[sid]['baseline'] for sid in endpoints}
    need(declared == set(native), method + ' baseline differs from native controls')


def gemini_axes(rows, columns, metadata, bindings):
    """Mirror the native stable ETP-first selection and shared/matched ETP pools."""
    need([r['column'] for r in rows] == columns == metadata['source_columns'],
         'GEMINI source column order mismatch')
    need(all(r['tp'] in ('ETP', 'LTP') and r['sample'] for r in rows), 'invalid GEMINI sample map')
    order = sorted(range(len(rows)), key=lambda i: rows[i]['tp'] != 'ETP')
    need(order == metadata['selected_column_indices'], 'GEMINI selected column order mismatch')
    late = list(dict.fromkeys(r['sample'] for r in rows if r['tp'] == 'LTP'))
    early = {}
    for row in rows:
        if row['tp'] == 'ETP':
            early.setdefault(row['sample'], set()).add(bindings[row['column']])
    need(early and late, 'GEMINI requires ETP and LTP samples')
    if early.keys().isdisjoint(late):
        need(len(early) == 1, 'GEMINI ambiguous shared baseline')
        shared = next(iter(early.values()))
        return {label: shared for label in late}
    need(early.keys() >= set(late), 'GEMINI incomplete matched baseline')
    return {label: early[label] for label in late}


def build(manifest):
    path=Path(manifest).resolve()
    manifest_bytes=path.read_bytes()
    m=parse_json(manifest_bytes)
    keys(m, ['schema','study','time_unit','constructs','samples','counts','runs','effects','reviews','provenance'])
    need(m['schema']=='tandem-observed-report-input-1', 'unsupported input schema')
    need(m['time_unit'] in ['hour','day'], 'explicit supported time unit required')
    for k in ['study','provenance']: text(m[k])
    cids={};aliases={}
    for c in m['constructs']:
        keys(c,['id','guide_a','guide_b','target_a','target_b','aliases','provenance'])
        for k in ['id','guide_a','guide_b','target_a','target_b','provenance']: text(c[k])
        need(c['id'] not in cids, 'duplicate construct identity'); cids[c['id']]=c
        need(isinstance(c['aliases'],list),'aliases must be list')
        for a in [c['id']]+c['aliases']:
            text(a);need(a not in aliases, 'ambiguous alias');aliases[a]=c['id']
    need(cids,'empty identity ledger')
    samples={}
    for s in m['samples']:
        keys(s,['id','time','unit','condition','culture','lineage','aliquot','reference','baseline','provenance'])
        for k in ['id','condition','culture','lineage','aliquot','reference','baseline','provenance']:text(s[k])
        need(s['unit']==m['time_unit'] and finite(s['time']) and s['time']>=0,'conflicting/invalid actual time')
        need(s['id'] not in samples, 'duplicate sample');samples[s['id']]=s
    need(samples,'empty sample ledger')
    for s in samples.values():
        need(s['baseline'] in samples, 'missing baseline')
        b=samples[s['baseline']]
        need(b['time']<=s['time'] and b['culture']==s['culture'] and b['lineage']==s['lineage'] and b['condition']==s['condition'], 'incompatible baseline')
    dependencies={str(path):hashlib.sha256(manifest_bytes).hexdigest()}
    snapshots={path:manifest_bytes}
    def source(ref):
        keys(ref,['path','sha256']);p=(path.parent/ref['path']).resolve()
        if p not in snapshots:
            snapshots[p]=p.read_bytes()
            dependencies[str(p)]=hashlib.sha256(snapshots[p]).hexdigest()
        need(dependencies[str(p)]==ref['sha256'], 'source hash mismatch: '+str(p))
        return p
    # Parse the bytes that were hashed, and check every declared digest.
    table_cache={}
    def read_table(p):
        if p not in table_cache:
            table_cache[p]=tsv(snapshots[p])
        return table_cache[p]
    values=[];warnings=[];native=[];crosswalk=[]
    def warning(subject, state, reason, provenance):
        warnings.append(dict(schema=VERSION,subject=subject,state=state,reason=reason,provenance=provenance,notice=NOTICE))
    def record(method, field, identity, sid, value, state, unit, scale, reference, profile, aggregation, locator, detail):
        need(state in STATES,'unknown state');need(value is None or finite(value),'invalid numeric value')
        need((value is not None)==(state in ['OBSERVED','FORCED'] or (state=='NONCONVERGED' and value is not None)), 'state/value conflict')
        s=samples[sid]
        pooled=isinstance(aggregation,list)
        ag=sorted(aggregation) if pooled else [sid]
        display_sample='aggregate:'+','.join(ag) if pooled else sid
        display_culture='aggregate:'+','.join(sorted({samples[i]['culture'] for i in ag})) if pooled else s['culture']
        display_lineage='aggregate:'+','.join(sorted({samples[i]['lineage'] for i in ag})) if pooled else s['lineage']
        display_baseline='aggregate:'+','.join(sorted({samples[i]['baseline'] for i in ag})) if pooled else s['baseline']
        values.append(dict(schema=VERSION,method=method,field=field,identity=identity,sample=display_sample,time=s['time'],time_unit=s['unit'],culture=display_culture,lineage=display_lineage,baseline=display_baseline,value=value,state=state,unit=unit,scale=scale,reference=reference,profile=profile,aggregation=aggregation,source=locator,details=detail,notice=NOTICE))
    counts_by_key={}
    for r in m['counts']:
        keys(r,['construct','sample','value','state','source','locator'])
        need(r['construct'] in cids and r['sample'] in samples,'unknown count identity')
        key=(r['construct'],r['sample']);need(key not in counts_by_key,'duplicate count')
        counts_by_key[key]=r
        p=source(r['source']);_,rr=read_table(p)
        keys(r['locator'],['row','column','identity_column','sample_column']);idx=r['locator']['row'];col=r['locator']['column']
        need(type(idx) is int and 0<=idx<len(rr) and col in rr[idx], 'invalid count locator')
        token=rr[idx][col]
        need(rr[idx].get(r['locator']['identity_column']) in [r['construct']]+cids[r['construct']]['aliases'],'count row identity mismatch')
        need((r['locator']['sample_column'] is None and col==r['sample']) or rr[idx].get(r['locator']['sample_column'])==r['sample'],'count sample identity mismatch')
        if r['state']=='OBSERVED':
            need(type(r['value']) is int and r['value']>=0 and token.isdecimal() and int(token)==r['value'],'count token/value mismatch')
        else:
            need(r['value'] is None and r['state'] in STATES-{'OBSERVED','FORCED','NONCONVERGED'},'invalid count state')
            need(NUMERIC_TOKEN.fullmatch(token.strip().replace('_','')) is None and rr[idx].get('status','').upper()==r['state'],'source does not support declared nonobserved count state')
        record('OBSERVED','count',r['construct'],r['sample'],r['value'],r['state'],'reads','integer',samples[r['sample']]['reference'],'supplied observed counts','construct',str(p)+'#'+dumps(r['locator']).strip(),{'original_token':token})
    need(len(counts_by_key)==len(cids)*len(samples),'incomplete planned count/state census')
    unique([r['id'] for r in m['runs']], 'duplicate run')
    for run in sorted(m['runs'],key=lambda r:r['id']):
        keys(run,['id','method','result','metadata','counts','sample_map','settings','groups','mapping','column_bindings','reference','provenance'])
        need(run['method'] in ['GRAPE','GEMINI'],'experimental/unknown method rejected; no research annex implemented')
        for k in ['id','reference','provenance']:text(run[k])
        result=source(run['result']); countpath=source(run['counts']);ch,cr=read_table(countpath)
        need(run['groups'],'missing aggregation groups')
        for group,sids in run['groups'].items():
            text(group);need(sids and all(s in samples for s in sids),'missing aggregation samples');unique(sids,'duplicate aggregation member')
            signature={(samples[s]['time'],samples[s]['unit'],samples[s]['condition'],samples[s]['reference']) for s in sids}
            need(len(signature)==1,'aggregation spans times/units/conditions/references')
        bindings=run['column_bindings'];need(all(v in samples for v in bindings.values()),'unknown native sample binding');unique(list(bindings.values()),'duplicate native sample binding')
        run['groups']={k:sorted(v) for k,v in run['groups'].items()}
        mapping=run['mapping'];unique([r['source_construct'] for r in mapping],'duplicate source construct mapping')
        mapping_by_source={r['source_construct']:r for r in mapping}
        for r in mapping:
            keys(r,['source_construct','construct','grape_identity','canonical'])
            need(r['construct'] in cids, 'mapping identity absent')
            c=cids[r['construct']];need(set(r['canonical'])=={c['target_a'],c['target_b']},'canonical mapping mismatch')
            need(isinstance(r['canonical'],list) and len(r['canonical']) in [1,2],'explicit canonical identity required')
        if run['method']=='GRAPE':
            need(run['sample_map'] is None and run['settings'] is None,'GRAPE does not accept GEMINI inputs')
            md=parse_json(snapshots[source(run['metadata'])]);keys(md,load(HERE/'grape-metadata-keys.json'));need(md['output_schema_version']=='tandem-grape-1','unknown GRAPE schema')
            need(md['behavior']=='safe' and md['tie_order_policy']=='stable_source_order','unsupported GRAPE profile')
            for fit in ['initial_regression','final_regression']:need(md[fit]['solver_backend']=='pure_rust_svd','unsupported GRAPE provider')
            need(md['result_sha256']==dependencies[str(result)] and md['input']['sha256']==dependencies[str(countpath)] and md['input']['bytes']==len(snapshots[countpath]),'GRAPE binding mismatch')
            header,rows=read_table(result);need(header==GRAPE,'unknown GRAPE columns');unique([r['pair_id'] for r in rows],'duplicate GRAPE result')
            need(len(rows)==md['final_row_count'] and [r['pair_id'] for r in rows]==md['result_order'],'GRAPE result census/order mismatch')
            need(set(md['retained_pair_ids'])=={r['pair_id'] for r in rows} and not set(md['removed_pair_ids'])&set(md['retained_pair_ids']),'GRAPE filter mismatch')
            need(md['removed_pair_count']==len(md['removed_pair_ids']),'GRAPE removed census mismatch')
            need(ch[:2]==['gRNA','GENE'],'unknown GRAPE count schema')
            need({r['gRNA'] for r in cr}=={r['source_construct'] for r in mapping} and len(cr)==len(mapping),'incomplete GRAPE mapping')
            need(set(run['groups'])=={'endpoint'},'GRAPE requires endpoint group')
            groups=run['groups']['endpoint']
            need(set(bindings)==set(ch[2:]) and set(groups)=={bindings[c] for c in md['treatment_samples']}, 'GRAPE treatment aggregation mismatch')
            need(all(samples[bindings[c]]['time']<=samples[groups[0]]['time'] for c in md['control_samples']),'GRAPE control time mismatch')
            for col in md['control_samples']+md['treatment_samples']:need(col in ch,'missing native count column')
            check_baseline('GRAPE', samples, groups, [bindings[c] for c in md['control_samples']])
            prov={r['pair_or_single_id']:r for r in md['row_provenance']};unique([r['pair_or_single_id'] for r in md['row_provenance']],'duplicate GRAPE provenance')
            for row in cr:
                r=mapping_by_source[row['gRNA']];c=cids[r['construct']]
                need(row['GENE']==r['grape_identity'] and row['gRNA'] in prov[r['grape_identity']]['construct_ids'],'GRAPE source identity mismatch')
                expected=prov[r['grape_identity']]['ordered_targets']
                need(expected==[c['target_a'],c['target_b']] or (len(expected)==1 and c['target_a']==c['target_b']==expected[0]),'GRAPE ordered meaning mismatch')
            profile='safe/pure_rust_svd/stable_source_order'
            for fit in ['initial_regression','final_regression']:
                need(md[fit]['solver_provider']=='nalgebra scalar Rust SVD' and md[fit]['solver_version']=='0.35.0' and md[fit]['status'] in ['FullRank','RankDeficient'],'unsupported GRAPE solver identity')
            need(md['variance_mode'] in ['global','local'] and md['centering_mode'] in ['reference','kde'],'unknown GRAPE settings')
            for fam in ['synthetic','suppressor']:need(md['significance_families'][fam]['size']==len(rows) and md['significance_families'][fam]['correction']=='BH','GRAPE significance family mismatch')
            planned={r['grape_identity'] for r in mapping if len(prov[r['grape_identity']]['ordered_targets'])==2 and len(set(prov[r['grape_identity']]['ordered_targets']))==2}
            for item in mapping:
                targets=prov[item['grape_identity']]['ordered_targets']
                if len(set(targets))==1:warning(run['id']+':'+item['construct'],'NOT_REQUESTED','GRAPE singleton or same-target control; not an exported ordered pair. Original native provenance retained.',str(countpath))
            need(planned==set(md['retained_pair_ids'])|set(md['removed_pair_ids']),'GRAPE planned result census mismatch')
            rows_by_pair={r['pair_id']:r for r in rows}
            for pid in sorted(planned):
                row=rows_by_pair.get(pid)
                for field in GRAPE[3:]:
                    value=None if row is None else float(row[field]);need(value is None or finite(value),'invalid GRAPE value')
                    if field=='std':need(value is None or value>=0,'invalid GRAPE std')
                    if field.startswith(('Pval','Padj')):need(value is None or 0<=value<=1,'invalid endpoint significance')
                    if row:need([row['first_target'],row['second_target']]==prov[pid]['ordered_targets'],'GRAPE targets mismatch')
                    state='REMOVED' if row is None else 'OBSERVED'
                    record('GRAPE',field,pid,groups[0],value,state,'probability' if field.startswith(('Pval','Padj')) else 'Z score' if field=='GI_Zscore' else 'log2 phenotype units (residual)' if field in ['GI_raw','initial_GI_raw'] else 'log2 phenotype units (single-effect difference)' if field=='dLFC' else 'log2 phenotype units (residual SD)' if field=='std' else 'log2 phenotype units (recentered)' if field=='fc_obs' else 'log2 phenotype units (regression prediction)','method-native',run['reference'],profile,sorted(groups),str(result)+'#'+pid+'/'+field,{'token':None if row is None else row[field],'ordered_targets':prov[pid]['ordered_targets'],'significance':md['significance_families'],'run':run['id'],'settings':{k:md[k] for k in ['centering_mode','reference_genes','variance_mode','half_window','monotone','genes']}})
            native.append({'run':run['id'],'metadata':md})
        else:
            need(run['metadata'] is None,'GEMINI metadata is embedded')
            d=parse_json(snapshots[result]);schema=load(HERE/'gemini-standard.schema.json');Draft202012Validator(schema).validate(d);gemini_semantics.standard(d,False)
            md=d['metadata']
            accepted_ordering = {
                'system_ICU_78.1_root': 'qualified local macOS ARM64 ICU78.1; no cross-platform claim',
                'bundled_ICU4C_78.1_root': 'private ICU4C 78.1 root data; see external validation record',
            }
            need(accepted_ordering[md['ordering_provider']] == md['platform_scope'], 'incoherent GEMINI ordering provenance')
            sm=source(run['sample_map']);settings=source(run['settings'])
            need(md['counts_input_sha256']==dependencies[str(countpath)] and md['sample_map_input_sha256']==dependencies[str(sm)] and md['configuration_file_sha256']==dependencies[str(settings)],'GEMINI source binding mismatch')
            need(md['prior_profile'] is None,'explicit vector-prior profile outside this bounded package')
            need(ch[:5]==['construct','guide_a','guide_b','target_a','target_b'],'unknown GEMINI count schema')
            sh,sr=read_table(sm);need(sh==['column','sample','tp'],'unknown GEMINI sample map')
            need(set(bindings)==set(ch[5:]),'missing native column bindings')
            baselines = gemini_axes(sr, ch[5:], md, bindings)
            control = md['settings']['control']
            controls = {control} if isinstance(control, str) else set(control)
            need(len(cr)==md['input_rows']==len(mapping) and {r['construct'] for r in cr}=={r['source_construct'] for r in mapping},'GEMINI input census mismatch')
            filtered=0;expected=set()
            for row in cr:
                r=mapping_by_source[row['construct']];c=cids[r['construct']]
                need([row[k] for k in ['guide_a','guide_b','target_a','target_b']]==[c[k] for k in ['guide_a','guide_b','target_a','target_b']],'GEMINI original ordered identity mismatch')
                need(row['construct']==row['guide_a']+';'+row['guide_b'],'GEMINI construct identity mismatch')
                need(set(r['canonical'])=={c['target_a'],c['target_b']},'canonical mapping mismatch')
                same=c['target_a']==c['target_b'];filtered+=same
                if same:warning(run['id']+':'+c['id'],'FILTERED','GEMINI same-target control; original counts retained',str(countpath))
                elif controls.intersection(r['canonical']):warning(run['id']+':'+c['id'],'NOT_REQUESTED','GEMINI control-linked single-gene input; not a pair observation',str(countpath))
                else:expected.add(';'.join(r['canonical']))
            need(filtered==md['same_target_filtered'],'same-target census mismatch')
            groups=run['groups']
            need(set(groups)==set(baselines),'GEMINI explicit LTP group/time mapping mismatch')
            pairs_by_id={}
            if d['status']=='success':
                pairs_by_id={r['pair']:r for r in d['pairs']}
                need(d['samples'] == list(baselines), 'GEMINI result sample order mismatch')
                need(set(pairs_by_id)==expected,'GEMINI planned pair census mismatch')
            conv=d['convergence'];warning(run['id'], 'NONCONVERGED' if d['status']=='error' else 'FORCED' if conv['force_results'] else 'OBSERVED',dumps(conv).strip(),str(result))
            for sample,sids in sorted(groups.items()):
                need(set(sids)=={bindings[r['column']] for r in sr if r['tp']=='LTP' and r['sample']==sample},'GEMINI sample aggregation mismatch')
                check_baseline('GEMINI', samples, sids, baselines[sample])
                if d['status']=='success':
                    idx=d['samples'].index(sample)
                    for row in d['genes']:
                        for field in ['effect_mean','effect_sd']:
                            record('GEMINI','gene_'+field,row['gene'],sids[0],row[field][idx],'FORCED' if conv['force_results'] else 'NONCONVERGED' if conv['stopping_status'] in ['iteration_limit','not_iterated'] else 'OBSERVED','latent gene effect','method-native',run['reference'],md['cavi_profile'],sorted(sids),str(result)+'#/genes/'+row['gene']+'/'+field,{'run':run['id'],'convergence':conv})
                for pid in sorted(expected):
                    if d['status']=='error':
                        record('GEMINI','effect_mean',pid,sids[0],None,'NONCONVERGED','latent effect','method-native',run['reference'],md['cavi_profile'],sorted(sids),str(result),d['error']);continue
                    row=pairs_by_id[pid]
                    fields={'effect_mean':row['effect_mean'][idx],'effect_sd':row['effect_sd'][idx]}
                    fields.update({k:v[idx] for k,v in row['scores'].items()})
                    fields.update({k:v[idx] for k,v in row.get('significance',{}).items()})
                    for field,value in fields.items():
                        state='MASKED' if value is None else 'FORCED' if conv['force_results'] else 'NONCONVERGED' if conv['stopping_status'] in ['iteration_limit','not_iterated'] else 'OBSERVED'
                        record('GEMINI',field,pid,sids[0],value,state,'probability' if field.startswith(('pvalue','fdr')) else 'latent effect' if field.startswith('effect') else 'GEMINI '+field+' score','method-native',run['reference'],md['cavi_profile'],sorted(sids),str(result)+'#/pairs/'+pid+'/'+field,{'canonical':row['genes'],'run':run['id'],'convergence':conv,'significance':'NOT_REQUESTED' if 'significance' not in row else 'deterministic_two_normal_v1'})
            native.append({'run':run['id'],'result':d})
        for row in cr:
            item=mapping_by_source[row['gRNA'] if run['method']=='GRAPE' else row['construct']]
            for col,sid in bindings.items():
                obs=counts_by_key[item['construct'],sid]
                need(obs['state']=='OBSERVED' and obs['value']==int(row[col]),'native/observed count or state disagreement')
            for col in (ch[2:] if run['method']=='GRAPE' else ch[5:]):need(row[col].isdigit() and int(row[col])<=10**9,'invalid native count token')
        for r in mapping:crosswalk.append(dict(run=run['id'],method=run['method'],**r))
    for r in m['effects']:
        keys(r,['construct','sample','value','state','unit','scale','reference','profile','source','locator','origin'])
        need(r['origin']=='OBSERVED_COMMON_BASELINE','experimental/unknown effect origin rejected')
        need(r['construct'] in cids and r['sample'] in samples,'unknown effect identity')
        need(r['scale'] in ['log2','ln','normalized_abundance'],'explicit descriptive scale required')
        for k in ['unit','reference','profile']:text(r[k])
        p=source(r['source']);_,rr=read_table(p);keys(r['locator'],['row','column','identity_column','sample_column']);idx=r['locator']['row'];need(type(idx) is int and 0<=idx<len(rr),'invalid effect row');v=rr[idx][r['locator']['column']]
        need(rr[idx].get(r['locator']['identity_column'])==r['construct'] and rr[idx].get(r['locator']['sample_column'])==r['sample'],'effect identity/sample mismatch')
        need((r['value'] is None and v=='null') or (finite(r['value']) and float(v)==r['value']),'supplied effect/source mismatch')
        record('SUPPLIED', 'common_baseline_level',r['construct'],r['sample'],r['value'],r['state'],r['unit'],r['scale'],r['reference'],r['profile'],'construct',str(p)+'#'+dumps(r['locator']).strip(),{'origin':r['origin']})
    effect_definitions={}
    for r in list(values):
        if r['method']=='SUPPLIED':
            key=tuple(r[k] for k in ['identity','culture','baseline','reference','unit','scale','profile'])
            effect_definitions[key]=r
    for key,template in sorted(effect_definitions.items()):
        for sid,sample in sorted(samples.items()):
            if sample['culture']==template['culture'] and sample['baseline']==template['baseline'] and not any(r['method']=='SUPPLIED' and r['identity']==template['identity'] and r['sample']==sid for r in values):
                record('SUPPLIED','common_baseline_level',template['identity'],sid,None,'NOT_ASSESSED',template['unit'],template['scale'],template['reference'],template['profile'],'construct',str(path)+'#/effects',{'reason':'Planned visit has no supplied level; not zero or an interpolated value'})
    for r in m['reviews']:
        keys(r,['subject','state','reason','provenance','origin']);need(r['origin']=='OBSERVED_REVIEW','experimental/unknown review origin rejected')
        need(r['state'] in STATES,'unknown review state')
        for k in ['subject','reason','provenance']:text(r[k])
        warning(r['subject'],r['state'],r['reason'],r['provenance'])
    for name in ['editing_lag','severe_depletion','control','shape','guide','culture','cumulative_effect_if_not_supplied']:
        warning(name,'NOT_ASSESSED','No calibrated detector; supplied observed evidence only. Editing completion and exact onset are not established.',m['provenance'])
    grids={tuple(sorted({s['time'] for s in samples.values() if s['culture']==c})) for c in {s['culture'] for s in samples.values()}}
    nc=len({s['culture'] for s in samples.values()});np=len({(c['target_a'],c['target_b']) for c in cids.values() if c['target_a']!=c['target_b']})
    envelope=np in [8,32] and ((nc==3 and grids in [{(0,1,2,3,4)},{(0,1,2,3,4,5)}]) or (nc==4 and grids=={(0,1,3,7,10)}))
    warning('reporting_scope','OBSERVED' if envelope else 'UNAVAILABLE','E05H finite reporting envelope' if envelope else 'UNSUPPORTED_REPORTING_SCOPE: viewable records only; no complete-series summary',m['provenance'])
    values.sort(key=lambda r:(r['method'],r['field'],r['identity'],r['reference'],r['time'],r['sample']))
    unique([(r['method'],r['field'],r['identity'],r['sample']) for r in values], 'duplicate value identity')
    for r in values:
        warning(r['method']+':'+r['identity']+':'+r['sample']+':'+r['field'],r['state'],'source state; value='+str(r['value']),r['source'])
    warnings.sort(key=lambda r:(r['subject'],r['state'],r['reason'],r['provenance']))
    crosswalk.sort(key=lambda r:(r['run'],r['source_construct']))
    return m,values,warnings,crosswalk,native,dependencies,envelope

def render(m, values, warnings):
    # One panel per field + identity + definition; no lines across visits or missing states.
    panels={}
    for idx,r in enumerate(values):
        if r['field'] not in ['count','GI_raw','strong','common_baseline_level']:continue
        key=tuple(str(r[k]) for k in ['method','field','identity','baseline','reference','unit','scale','profile'])+(dumps(r['details'].get('settings',{})).strip(),)+(str(sorted({next(s['culture'] for s in m['samples'] if s['id']==i) for i in r['aggregation']})) if isinstance(r['aggregation'],list) else r['culture'],)
        panels.setdefault(key,[]).append((idx,r))
    out=['<svg xmlns="http://www.w3.org/2000/svg" width="1240" height="HEIGHT">','<rect width="100%" height="100%" fill="white"/>']
    def label(x,y,s,size=12):out.append('<text x="%s" y="%s" font-size="%s" font-family="monospace">%s</text>'%(x,y,size,html.escape(str(s))))
    label(20,25,m['study'],16);label(20,48,NOTICE,11)
    label(20,65,'Plotted fields: count, GRAPE GI_raw, GEMINI strong, supplied common-baseline level. All fields and exact sources in tables.',9)
    plot=[];y=90
    for key,rs in sorted(panels.items()):
        for i,part in enumerate(key):label(20,y+i*16,part,11)
        top=y+len(key)*16+25;left=100;width=1000;height=95
        times=[s['time'] for s in m['samples']];lo,hi=min(times),max(times);span=hi-lo or 1
        nums=[r['value'] for _,r in rs if r['value'] is not None];vmin=min(nums+[0]);vmax=max(nums+[0]);vs=vmax-vmin or 1
        out.append('<path d="M100 %s H1100" stroke="#777" fill="none"/>'%(top+height))
        label(20,top+12,format(vmax,'.5g'));label(20,top+height,format(vmin,'.5g'))
        for idx,r in rs:
            x=left+width*(r['time']-lo)/span
            if r['value'] is None:
                yy=top+height/2;out.append('<path data-row="%s" data-state="%s" d="M%s %s l8 8 m-8 0 l8 -8" stroke="#b11"/>'%(idx,r['state'],x-4,yy-4));label(x,top+height+35,r['state'],9)
            else:
                yy=top+height-height*(r['value']-vmin)/vs
                out.append('<circle data-row="%s" data-value="%s" data-time="%s" data-state="%s" cx="%.9f" cy="%.9f" r="4" fill="%s"/>'%(idx,r['value'],r['time'],r['state'],x,yy,'#d30' if r['value']==0 else '#246'))
                label(x+6,yy-8,r['state'],9)
                if r['value']==0:label(x+6,yy,'ZERO',9)
            label(x,top+height+15,str(r['time'])+' '+r['time_unit'],9)
            plot.append({'row':idx,'x':x,'time':r['time'],'value':r['value'],'state':r['state'],'source':r['source']})
        label(20,top+height+54,'Full source locators: longitudinal_values.tsv (same row indices as plot_records.json)',9)
        y=top+height+82
    label(20,y,'States and warnings (no interpolation; all points are source values)',14);y+=22
    for r in warnings:
        if r['reason'].startswith('source state;'):continue
        for chunk in [r['subject']+' | '+r['state'],r['reason'],r['provenance']]:
            for i in range(0,len(chunk),165):label(20,y,chunk[i:i+165],10);y+=15
        y+=10
    out.append('</svg>')
    return '\n'.join(out).replace('height="HEIGHT"','height="%s"'%(y+20)),plot

def summarize(m, values, envelope):
    groups={}
    for r in values:
        if r['field'] not in ['count','GI_raw','strong','common_baseline_level']:continue
        agg=sorted({next(s['culture'] for s in m['samples'] if s['id']==i) for i in r['aggregation']}) if isinstance(r['aggregation'],list) else [r['culture']]
        key=tuple(str(r[k]) for k in ['method','field','identity','baseline','reference','unit','scale','profile'])+(str(agg),dumps(r['details'].get('settings',{})).strip())
        groups.setdefault(key,[]).append(r)
    out=[]
    for key,rs in sorted(groups.items()):
        rs.sort(key=lambda r:(r['time'],r['sample']))
        planned={s['id'] for s in m['samples'] if s['culture']==rs[0]['culture'] and s['baseline']==rs[0]['baseline']}
        complete=envelope and {r['sample'] for r in rs}==planned and all(r['value'] is not None and r['state']=='OBSERVED' for r in rs) and len({r['time'] for r in rs})==len(rs) and len(rs)>1
        out.append({'definition':list(key),'state':'OBSERVED' if complete else 'NOT_ASSESSED','first':rs[0]['value'] if complete else None,'last':rs[-1]['value'] if complete else None,'span_difference':rs[-1]['value']-rs[0]['value'] if complete else None,'adjacent_differences':[b['value']-a['value'] for a,b in zip(rs,rs[1:])] if complete else None,'rule':'Same definition only; complete observed series. No rates, tests, summing levels or interpolation. Unverified scope or unavailable members withhold summary.'})
    return out

def run(manifest, output):
    m,values,warnings,crosswalk,native,deps,envelope=build(manifest)
    svg,plot=render(m,values,warnings)
    output=Path(output);need(not output.exists(),'output must not exist');output.mkdir(parents=True)
    write_tsv(output/'longitudinal_values.tsv',values,list(values[0]) if values else ['schema'])
    write_tsv(output/'states_and_warnings.tsv',warnings,list(warnings[0]))
    for name,data in [('identity_records.json',{'schema':VERSION,'constructs':sorted(m['constructs'],key=lambda c:c['id']),'crosswalk':crosswalk}),('time_records.json',{'schema':VERSION,'samples':sorted(m['samples'],key=lambda s:(s['time'],s['id']))}),('upstream_records.json',native),('plot_records.json',plot),('descriptive_summaries.json',summarize(m,values,envelope))]: (output/name).write_text(dumps(data))
    (output/'report.svg').write_text(svg+'\n')
    (output/'report.txt').write_text(m['study']+'\n'+NOTICE+'\n\n'+(output/'longitudinal_values.tsv').read_text()+'\n'+(output/'states_and_warnings.tsv').read_text())
    code={str(p.relative_to(HERE)):digest(p) for p in sorted(HERE.rglob('*')) if p.is_file() and '__pycache__' not in p.parts}
    manifest_record={'schema':VERSION,'input_schema':m['schema'],'product':'TANDEM longitudinal interpretation and safeguards','temporal_estimator_used':False,'experimental_output_included':False,'experimental_policy':'EXPERIMENTAL_DISABLED_BY_DEFAULT; no annex/opt-in implemented; experimental imports rejected','temporal_P01_P02':'BLOCKED','reporting_scope':'VERIFIED_TEMPLATE_SHAPE' if envelope else 'UNSUPPORTED_REPORTING_SCOPE','sources':deps,'source_code':code,'runtime':{'python':sys.version,'platform':platform.platform(),'font':'SVG monospace viewer font; no cross-platform pixel equality claim'},'notice':NOTICE,'outputs':{p.name:digest(p) for p in sorted(output.iterdir())}}
    (output/'report_manifest.json').write_text(dumps(manifest_record))
    return manifest_record

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);args=ap.parse_args()
    try:run(args.input,args.output)
    except (ValueError,KeyError,TypeError,IndexError,OSError,ValidationError) as e:print('REJECTED: '+str(e),file=sys.stderr);return 2
    return 0
if __name__=='__main__':sys.exit(main())
