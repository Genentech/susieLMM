"""All four doses: paired AP contrasts and a simultaneous bootstrap interval."""
import csv
import importlib.util
import os
from pathlib import Path
import sys
import numpy as np
assert os.environ.get('SLURM_JOB_ID')
source=Path(__file__).parents[1]/'chemical_pc_comparison/audit_section35.py'
spec=importlib.util.spec_from_file_location('audit',source)
audit=importlib.util.module_from_spec(spec);spec.loader.exec_module(audit)
root=Path(sys.argv[1])/'summary'
rows=audit.read_csv(root/'mappings.csv')
names=sorted({r['Drug'].strip() for r in rows})
ann={r['Drug'].strip():audit.tokens(r['target']) for r in rows}
ii,jj=np.triu_indices(len(names),1)
truth=np.array([bool(ann[names[i]]&ann[names[j]]) for i,j in zip(ii,jj)])
methods=['susie_mean','susie_pc','RNA Fingerprinting (official)','lmm_mean']
doses=['10','100','1000','10000']
cache={}
for dose in doses:
    for method in methods:
        sets={r['Drug'].strip():audit.genes(r[method]) for r in rows if r['Dose (nM)']==dose}
        shared=np.array([len(sets[names[i]]&sets[names[j]]) for i,j in zip(ii,jj)])
        union=np.array([len(sets[names[i]]|sets[names[j]]) for i,j in zip(ii,jj)])
        score=np.divide(shared,union,out=np.zeros(len(shared)),where=union>0)
        order=np.argsort(-score,kind='stable')
        ends=np.r_[np.flatnonzero(np.diff(score[order])!=0),len(order)-1]
        cache[(dose,method)]=(order,ends)
def weighted_ap(weights,key):
    order,ends=cache[key]
    w=weights[order]
    tp=np.cumsum(w*truth[order])[ends]
    denominator=np.cumsum(w)[ends]
    return np.sum(np.diff(np.r_[0,tp])/tp[-1]*np.divide(tp,denominator,out=np.zeros_like(tp),where=denominator>0))
contrasts=[(d,m) for d in doses for m in methods[:-1]]
original=np.array([weighted_ap(np.ones(len(ii)),(d,'lmm_mean'))-weighted_ap(np.ones(len(ii)),(d,m)) for d,m in contrasts])
rng=np.random.default_rng(20260915)
draws=np.empty((5000,len(contrasts)))
for b in range(len(draws)):
    counts=rng.multinomial(len(names),np.ones(len(names))/len(names))
    weights=(counts[ii]*counts[jj]).astype(float)
    ap={key:weighted_ap(weights,key) for key in cache}
    draws[b]=[ap[d,'lmm_mean']-ap[d,m] for d,m in contrasts]
# A common maximum-absolute-error radius covers all 12 dose/comparator
# contrasts together under the paired compound bootstrap approximation.
radius=np.quantile(np.max(np.abs(draws-original),axis=1),.95)
out=[]
for j,(dose,method) in enumerate(contrasts):
    out.append(dict(dose=dose,method='lmm_mean',comparator=method,difference=original[j],
        pointwise_p025=np.quantile(draws[:,j],.025),pointwise_p975=np.quantile(draws[:,j],.975),
        simultaneous_lower=original[j]-radius,simultaneous_upper=original[j]+radius,n_bootstrap=len(draws)))
audit.write_csv(root/'dose_paired_compound_bootstrap.csv',out)
for row in out: print(row)
