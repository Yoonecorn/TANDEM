# SPDX-License-Identifier: MIT OR Apache-2.0
# Copyright (c) 2026 TANDEM contributors; upstream notices retained.
"""Validate draft2020-12 structure plus data-dependent GEMINI axis/mask invariants.
Use the installed TANDEM environment for standalone checks.
No external references, network, scientific refit or output regeneration.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,math,sys
FAMILIES=['strong','sensitive_lethality','sensitive_recovery']
SCHEMAS={'tandem-gemini-standard-1':'tandem-gemini-standard-1.schema.json','tandem-gemini-qualification-2':'tandem-gemini-qualification-2.schema.json'}
def die_constant(x):raise ValueError('Non-JSON nonfinite token:'+x)
def finite_float(x):
 v=float(x)
 if not math.isfinite(v):raise ValueError('JSON number exceeds finite f64 range:'+x)
 return v
def load(p):return json.loads(Path(p).read_text(),parse_constant=die_constant,parse_float=finite_float)
def reject_nonfinite_tree(x,path='$'):
 if isinstance(x,float)and not math.isfinite(x):raise ValueError('Unexpected nonfinite number at '+path)
 if isinstance(x,dict):
  for k,v in x.items():reject_nonfinite_tree(v,path+'.'+k)
 elif isinstance(x,list):
  for i,v in enumerate(x):reject_nonfinite_tree(v,path+'['+str(i)+']')
def need(ok,why):
 if not ok:raise ValueError(why)
def axes(table):
 rows,cols,values=table['rows'],table['columns'],table['values']
 need(len(values)==len(rows),'matrix row/identity mismatch')
 need(all(len(row)==len(cols)for row in values),'matrix column/identity mismatch')
 return rows,cols,values
def vector(v):
 if v['names']is not None:need(len(v['names'])==len(v['values']),'named vector length mismatch')
def mixture(s):
 for family,f in s['families'].items():
  model=f.get('model',f);p=model['parameters'];need(abs(sum(p['weights'])-1)<=4*sys.float_info.epsilon,'mixture weights not normalized');need(p['means'][0]<=p['means'][1],'mixture component means not canonical')
  starts=model.get('diagnostics',model)['starts'];need([a['start']for a in starts]==list(range(7)),'mixture start identity/order mismatch')
  selected=model.get('diagnostics',model)['selected_start'];need(starts[selected]['status']=='converged','selected mixture start not converged')
  if 'null_values'in f:need(len(model['responsibilities_component0'])==len(f['null_values']),'null/responsibility length mismatch')
def standard(x,cli):
 md=x['metadata'];c=x['convergence'];need(len(c['mae'])==c['iterations_completed']+1,'MAE length mismatch');need(c['iterations_completed']<=c['max_iterations'],'iteration count exceeds limit')
 need((c['max_iterations'],c['threshold'],c['force_results'])==(md['settings']['iterations'],md['settings']['threshold'],md['settings']['force']),'convergence/settings mismatch')
 if c['iterations_completed']==0:need(c['last_mae_change']is None,'uniterated delta must be null')
 else:need(abs(c['last_mae_change']-(c['mae'][-1]-c['mae'][-2]))<=1e-12+1e-12*abs(c['last_mae_change']),'MAE delta mismatch')
 need(md['input_rows']==md['prepared_rows']+md['same_target_filtered'],'input/filter accounting mismatch');need(sorted(md['selected_column_indices'])==list(range(len(md['source_columns']))),'column selection must be a permutation')
 if cli:need(x['status']=='success'and'configuration_file_sha256'in md,'CLI must publish only success with exact settings-file hash')
 if x['status']=='error':need(c['stopping_status']=='mae_increase','NonConvergence requires mae_increase diagnostics');return
 m=len(x['samples']);genes=[r['gene']for r in x['genes']];pairs=[r['pair']for r in x['pairs']];need(len(set(genes))==len(genes),'duplicate gene identity');need(len(set(pairs))==len(pairs),'duplicate pair identity')
 for row in x['genes']+x['pairs']:need(len(row['effect_mean'])==len(row['effect_sd'])==m,'effect/sample dimensions mismatch')
 for row in x['pairs']:
  need(all(g in genes for g in row['genes'])and row['pair']==';'.join(row['genes']),'pair/gene identities mismatch')
  for family in FAMILIES:
   score=row['scores'][family];need(len(score)==m,'score/sample dimensions mismatch')
   if 'significance'in row:
    p=row['significance']['pvalue_'+family];q=row['significance']['fdr_'+family];need(len(p)==len(q)==m,'significance/sample dimensions mismatch');need(all((a is None)==(b is None)==(z is None)for a,b,z in zip(p,q,score)),'score/p/FDR masks mismatch');need(all(a is None or b+1e-12>=a for a,b in zip(p,q)),'FDR smaller than p-value')
 if 'significance'in x:need(x['significance']['control_pairs']==md['settings']['nc_pairs'],'significance/configured controls mismatch');mixture(x['significance'])
def qualification(x,cli):
 md=x['metadata'];prepared=x['prepared'];ids,columns,counts=axes(prepared['counts']);n=len(ids);need([r['rowname']for r in prepared['guides']]==ids,'prepared guide/count ordering mismatch');need([r['colname']for r in prepared['samples']]==columns,'sample map/count ordering mismatch')
 need([r['construct']for r in md['source_rows']]==ids,'source/count row ordering mismatch');need(sorted(md['selected_column_indices'])==list(range(len(md['source_columns']))),'column selection must be a permutation');need([md['source_columns'][i]for i in md['selected_column_indices']]==columns,'source-column permutation mismatch')
 for row,c in zip(md['source_rows'],counts):need(len(row['count_tokens'])==len(columns)and all(int(a)==b for a,b in zip(row['count_tokens'],c)),'exact count-token mapping mismatch');need(row['construct']==';'.join(row['guides']),'construct/guide identity mismatch')
 samples=[]
 for row in prepared['samples']:
  if row['TP']=='LTP'and row['samplename']not in samples:samples.append(row['samplename'])
 need(axes(x['preprocessing']['LFC'])[:2]==(ids,samples),'LFC axes mismatch')
 if 'normalized_counts'in x['preprocessing']:need(axes(x['preprocessing']['normalized_counts'])[:2]==(ids,columns),'normalized-count axes mismatch')
 def model(a):
  for key,v in a.items():
   if 'rows'in v:axes(v)
   else:vector(v)
  need(a['x']['names']==a['x2']['names']and a['xx']['names']==a['xx2']['names'],'posterior vector identities mismatch')
  for mean,second in [('y','y2'),('s','s2')]:
   if mean in a:need(axes(a[mean])[:2]==axes(a[second])[:2]and a[mean]['columns']==samples,'posterior mean/moment axes mismatch')
  for k in ['alpha','beta','beta_prior','residuals']:
   if k in a:need(axes(a[k])[:2]==(ids,samples),'construct/sample axes mismatch:'+k)
  if 'prior_shape'in a:need(set(a['prior_shape']['names'])==set(samples),'prior_shape sample identities mismatch')
 model(x['final']);need(len(x['final']['mae']['values'])==md['iterations_completed']+1,'final MAE length mismatch')
 expected=['initialize_x','initialize_y','initialize_s','initialize_tau','update_mae']+['update_x_pb','update_y_pb','update_s_pb','update_tau_pb','update_mae']*md['iterations_completed'];need([a['stage']for a in x['checkpoints']]==expected,'checkpoint stage/iteration progression mismatch')
 for cp in x['checkpoints']:model(cp['model'])
 pairs=x['final']['s']['rows']
 for key,v in x['scores'].items():need(axes(v)[:2]==(pairs,samples),'score axes mismatch:'+key)
 if 'significance'in x:
  need(x['significance']['control_pairs']==md['settings']['nc_pairs'],'significance/configured controls mismatch');mixture(x['significance'])
  for family in FAMILIES:
   for sr,pr,qr in zip(x['scores'][family]['values'],x['scores']['pvalue_'+family]['values'],x['scores']['fdr_'+family]['values']):need(all((a=='NA')==(b=='NA')==(c=='NA')for a,b,c in zip(sr,pr,qr)),'qualification significance masks mismatch')
 if cli:need(x['status']=='success'and'configuration_file_sha256'in md,'CLI must publish only success with exact settings-file hash')
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('instances', nargs='+')
    ap.add_argument('--schema-dir', type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument('--cli', action='store_true')
    ap.add_argument('--report', type=Path)
    args = ap.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parent / 'vendor'))
    try:
        from jsonschema import Draft202012Validator
    except ImportError:
        ap.error('Use the Python environment created by install.sh.')

    validators = {}
    reports = []
    schemas_valid = True
    for path in args.instances:
        try:
            raw = Path(path).read_bytes()
            instance = json.loads(raw.decode('utf-8'), parse_constant=die_constant,
                                  parse_float=finite_float)
            reject_nonfinite_tree(instance)
            version = instance['metadata']['schema']
            need(version in SCHEMAS, 'unsupported result schema')
            if version not in validators:
                source = args.schema_dir / SCHEMAS[version]
                if version == 'tandem-gemini-standard-1' and not source.exists():
                    source = args.schema_dir / 'gemini-standard.schema.json'
                try:
                    schema = load(source)
                    Draft202012Validator.check_schema(schema)
                    validators[version] = Draft202012Validator(schema)
                except Exception:
                    schemas_valid = False
                    raise
            errors = list(itertools.islice(validators[version].iter_errors(instance), 20))
            need(not errors, '; '.join('/' + '/'.join(map(str, e.absolute_path)) +
                                      ': ' + e.message for e in errors))
            check = standard if version == 'tandem-gemini-standard-1' else qualification
            check(instance, args.cli)
            reports.append({'path': str(Path(path).resolve()), 'decision': 'PASS',
                            'schema': version, 'bytes': len(raw),
                            'sha256': hashlib.sha256(raw).hexdigest()})
        except Exception as error:
            reports.append({'path': str(Path(path).resolve()), 'decision': 'FAIL',
                            'error': str(error)})
    result = {'schemas_meta_valid': schemas_valid and bool(validators),
              'validator': 'jsonschema Draft202012Validator + documented cross-field checks',
              'instances': reports}
    if args.report:
        args.report.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(result, indent=2, allow_nan=False))
    return int(any(r['decision'] == 'FAIL' for r in reports))


if __name__ == '__main__':
    sys.exit(main())
