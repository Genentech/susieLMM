#!/usr/bin/env python3
"""Fixed annotation-retrieval endpoints for every revision arm."""
import importlib.util
import itertools
import os
from pathlib import Path
import sys
import numpy as np

assert os.environ.get('SLURM_JOB_ID'), 'Use a Slurm allocation'
source = Path(__file__).with_name('retrieval_metrics.py')
spec = importlib.util.spec_from_file_location('audit', source)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
root = Path(sys.argv[1]) / 'summary'
rows = audit.read_csv(root / 'mappings.csv')
methods = ['susie_mean','lmm_mean','susie_pc','RNA Fingerprinting (official)']
if 'lmm_mean_covariance' in rows[0]: methods.append('lmm_mean_covariance')
names = sorted({r['Drug'].strip() for r in rows})
annotations = {r['Drug'].strip():audit.tokens(r['target']) for r in rows}
ii,jj = np.triu_indices(len(names),1)
truth = np.array([bool(annotations[names[i]] & annotations[names[j]]) for i,j in zip(ii,jj)])
assert len(names)==188 and len(truth)==17578 and truth.sum()==979
summaries,curves,all_scores = [],[],{}
for dose in ['all','10','100','1000','10000']:
    for method in methods:
        sets = {name:set() for name in names}
        n_conditions = 0
        for row in rows:
            if dose=='all' or row['Dose (nM)']==dose:
                sets[row['Drug'].strip()].update(audit.genes(row[method]))
                n_conditions += bool(row[method])
        shared = np.array([len(sets[names[i]] & sets[names[j]]) for i,j in zip(ii,jj)])
        union = np.array([len(sets[names[i]] | sets[names[j]]) for i,j in zip(ii,jj)])
        score = np.divide(shared,union,out=np.zeros(len(shared)),where=union>0)
        summaries.append(dict(method=method,dose=dose,drugs_mapped=sum(map(bool,sets.values())),
             conditions_mapped=n_conditions,**audit.metrics(truth,shared,score)))
        if dose=='all':
            all_scores[method]=(shared,score)
            for threshold in sorted(set(score[score>0]),reverse=True):
                pred=score>=threshold
                curves.append(dict(method=method,threshold=threshold,precision=float(truth[pred].mean()),
                                  recall=float(np.sum(truth & pred)/truth.sum()),n_predictions=int(pred.sum())))
audit.write_csv(root/'target_retrieval.csv',summaries)
audit.write_csv(root/'target_pr_curves.csv',curves)
# Secondary endpoints, retained for every arm: broader pathway agreement and
# equal weight per evaluable compound, including unmapped compounds.
pathways = {r['Drug'].strip():audit.tokens(r['pathway'])-{'others','unknown','na','n/a'} for r in rows}
pathway_truth = np.array([bool(pathways[names[i]] & pathways[names[j]]) for i,j in zip(ii,jj)])
pathway_valid = np.array([bool(pathways[names[i]]) and bool(pathways[names[j]]) for i,j in zip(ii,jj)])
secondary, per_compound = [], []
for endpoint, labels in [('target',truth),('pathway',pathway_truth)]:
    valid = np.ones(len(truth),dtype=bool) if endpoint=='target' else pathway_valid
    for method in methods:
        shared, score = all_scores[method]
        aps = []
        for index, drug in enumerate(names):
            mask = ((ii==index) | (jj==index)) & valid
            positives = int(labels[mask].sum())
            ap = audit.average_precision(labels[mask],score[mask]) if positives else float('nan')
            if positives: aps.append(ap)
            per_compound.append(dict(endpoint=endpoint,method=method,drug=drug,
                                     positive_peers=positives,average_precision=ap))
        secondary.append(dict(endpoint=endpoint,method=method,
             macro_average_precision=float(np.mean(aps)),evaluable_compounds=len(aps),
             **audit.metrics(labels[valid],shared[valid],score[valid])))
audit.write_csv(root/'secondary_annotation_metrics.csv',secondary)
audit.write_csv(root/'per_compound_retrieval.csv',per_compound)
comparisons=[('lmm_mean','susie_mean'),('lmm_mean','RNA Fingerprinting (official)'),
             ('lmm_mean','susie_pc')]
if 'lmm_mean_covariance' in methods:
    comparisons += [('lmm_mean_covariance',m) for m in
                    ['susie_mean','lmm_mean','susie_pc','RNA Fingerprinting (official)']]
estimate_methods=sorted({m for pair in comparisons for m in pair})
draws={(a,b,k):[] for a,b in comparisons for k in ['precision','recall','average_precision']}
rng=np.random.default_rng(20260914)
for rep in range(1000):
    counts=rng.multinomial(len(names),np.ones(len(names))/len(names))
    weights=(counts[ii]*counts[jj]).astype(float)
    estimates={m:audit.metrics(truth,*all_scores[m],weights) for m in estimate_methods}
    for a,b in comparisons:
        for k in ['precision','recall','average_precision']:
            draws[(a,b,k)].append(estimates[a][k]-estimates[b][k])
intervals=[]
for (a,b,k),values in draws.items():
    estimate=audit.metrics(truth,*all_scores[a])[k]-audit.metrics(truth,*all_scores[b])[k]
    intervals.append(dict(method=a,comparator=b,metric=k,difference=estimate,
        bootstrap_p025=float(np.quantile(values,.025)),bootstrap_p975=float(np.quantile(values,.975))))
audit.write_csv(root/'paired_compound_bootstrap.csv',intervals)
print('All-dose target retrieval:')
for row in summaries:
    if row['dose']=='all': print(row)
