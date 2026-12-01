#!/usr/bin/env python3
"""Run the three check programs and the exact rounding and scope checks; write audit/verification.json."""
import os,sys,subprocess,time,json
from pathlib import Path
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent
for script in ['pfr_checks','torsion_constants','covering_checks']:
 t=time.monotonic()
 with (ROOT/'audit'/(script+'_run.log')).open('w') as log:subprocess.run([sys.executable,'-u','audit/'+script+'.py'],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
 print('PASS',script,round(time.monotonic()-t,2),flush=True)
p=json.loads((ROOT/'audit/pfr_results.json').read_text());assert all(x['failures']==0 for x in p['checks'].values())
t=json.loads((ROOT/'audit/torsion_results.json').read_text())
for k in ['NAF_bound_failures','generic_tree_and_root_failures','MST_2_125_bound_failures','displayed_prime_power_table_mismatches','universal_composite_bound_failures','benchmark_mismatches','composite_table_mismatches']:assert not t[k],k
c=json.loads((ROOT/'audit/covering_results.json').read_text());assert all(not r['failures'] for r in c['results'])
# Exact directed rounding failures, plus success of repaired four-decimal bounds.
def pd(x):return x*x-F(93,4)*x-F(81,8)
def ps(x):return x*x-F(224,3)*x-36
assert pd(F('24.6776')-1)==-F(179,390625)
assert ps((F('57.3593')-1)*F(4,3))==-F(10351,56250000)
assert pd(F('24.6777')-1)>0 and ps((F('57.3594')-1)*F(4,3))>0
sys.path.insert(0,str(ROOT/'audit'));from entropy_core import H,conv
U={0:F(1,2),1:F(1,2)};two={0:F(1,2),2:F(1,2)};neg={0:F(1,2),3:F(1,2)}
sumlaw=conv(U,two,lambda a,b:(a+b)%4);difflaw=conv(U,neg,lambda a,b:(a+b)%4)
assert sumlaw=={i:F(1,4) for i in range(4)} and difflaw=={0:F(1,2),1:F(1,4),3:F(1,4)}
r={'status':'PASS','pfr_cases':sum(x['checks'] for x in p['checks'].values()),'exact_symbolic_identities':sum(x['checks'] for x in p['checks'].values() if x.get('exact_symbolic')),'prime_powers':t['prime_powers_checked'],'covering_pairs':sum(x['set_subgroup_pairs'] for x in c['results']),'covering_sets':sum(x['all_nonempty_sets'] for x in c['results']),'safe_decimal_bounds':{'C_d(3)':'24.6777','C_sigma(4)':'57.3594'},'scope_counterexample':'exact Z/4Z laws checked; missing qG=0 fails'}
(ROOT/'audit/verification.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
