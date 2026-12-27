"""Post hoc exclusion of the one record shortened by --keeplength."""
from pathlib import Path
import csv,collections,itertools
from statistics import mean
base=Path(__file__).resolve().parents[1]
path=next((base/'data/expanded').glob('08_fixed*/prim_relative/sequence_prim_divergence.tsv'))
with (base/'results/S1.tsv').open() as f:
    drop,=[r['header'] for r in csv.DictReader(f,delimiter='\t') if int(r['fixed97_nt_lost'])]
groups=collections.defaultdict(lambda:collections.defaultdict(list))
with path.open() as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['sequence_id']==drop: continue
        for m,num,den in [('substitution',int(r['substitutions']),int(r['sub_comparable'])),('structural',int(r['gains'])+int(r['losses']),int(r['struct_evaluable']))]:
            if den:groups[r['module'],m][r['species'],r['family']].append(num/den)
res=[]
for (module,metric),g in groups.items():
    species=sorted(set(s for s,f in g))
    assert len(species)==16 and len(g)==32
    leu,ser=[[round(mean(g[s,f]),6) for s in species] for f in ('Leu','Ser')]
    diff=[round(a*1e6)-round(b*1e6) for a,b in zip(ser,leu)]
    if not any(diff):continue
    sums=[0]
    for x in diff:sums=[v+y for v in sums for y in (-x,x)]
    p=sum(abs(v)>=abs(sum(diff)) for v in sums)/len(sums)
    res.append([module,metric,mean(leu),mean(ser),mean(diff)/1e6,p])
res.sort(key=lambda row:row[-1])
q=1
for i in reversed(range(len(res))):
    q=min(q,res[i][-1]*len(res)/(i+1))
    res[i].append(q)
with (base/'results/exclude_shortened.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('module metric Leu Ser delta flip_p BH'.split())
    w.writerows(res)
