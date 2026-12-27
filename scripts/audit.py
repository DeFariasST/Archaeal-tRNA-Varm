"""Recount sequence strings in the saved Cytoscape population."""
import csv, re, collections
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results'
out.mkdir(exist_ok=True)
def save(name,h,rows):
    with (out/(name+'.tsv')).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(h.split())
        w.writerows(rows)
with (root/'network/results/nodes.tsv').open() as f:
    data={r['node_id']:(r['family'],r['seq'].upper().replace('T','U')) for r in csv.DictReader(f,delimiter='\t')}
counts=collections.Counter((fam,len(s)) for fam,s in data.values())
sizes=collections.Counter(fam for fam,s in data.values())
assert sizes=={'Leu':1071,'Ser':816}
save('lengths','family length_nt n total percent',[(f,i,counts[f,i],sizes[f],round(100*counts[f,i]/sizes[f],5)) for f in ('Leu','Ser') for i in range(13,19)])
tests=[
('Leu','GGC_GCC_14','UGGCGNNGGCCNNC',289),
('Leu','AAG','UGGCGAAGGCCNNC',126),('Leu','cluster1_exact','UGGCGAAGGCCUGC',80),
('Leu','UAG','UGGCGUAGGCCNNC',143),('Leu','UAG_exact','UGGCGUAGGCCUGC',118),
('Leu','CAG','UGGCGCAGGCCNNC',12),('Leu','UUG','UGGCGUUGGCCUGC',8),
('Ser','S1_A','UAGGC.*GCCUGC',16),('Ser','S1_G','UGGGC.*GCCUGC',0),
('Ser','S1_CAC','UGGGC.*GCCCAC',9),('Ser','S1_CGC','UGGGC.*GCCCGC',66),
('Ser','S1_CCC','UGGGC.*GCCCCC',0),('Ser','S1_CUC','UGGGC.*GCCCUC',4),
('Ser','S1star','UNNGGC.*GCCNNNC',68),('Ser','S2','UGGC.*GCCNC',68)]
rows=[]
hits=[]
for fam,label,pat,reported in tests:
    m=[(i,s) for i,(f,s) in data.items() if f==fam and re.fullmatch(pat.replace('N','[ACGU]'),s)]
    hits.extend((label,i,s) for i,s in m)
    rows.append((fam,label,pat,reported,len(m),len(m)-reported))
save('motifs','family rule RNA_pattern Table2_count observed difference',rows)
save('motif_records','rule node_id RNA',hits)
save('strings','family RNA count',[(f,s,n) for (f,s),n in sorted(collections.Counter(data.values()).items())])
broad=[(i,s) for i,(f,s) in data.items() if f=='Leu' and len(s)==14 and s[1:4]=='GGC' and s[8:11]=='GCC' and not re.fullmatch('UGGCG..GGCC..C',s)]
save('additional_Leu','node_id RNA',broad)
