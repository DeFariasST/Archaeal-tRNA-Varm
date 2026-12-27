import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import csv
p=Path(__file__).resolve().parents[1]/'results'
with (p/'lengths.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
fig,axes=plt.subplots(1,2,figsize=(7.3,3.1),layout='constrained')
for ax,f,c in zip(axes,['Leu','Ser'],['#116875','#aa4f29']):
    r=[x for x in rows if x['family']==f]
    v=[int(x['n']) for x in r]
    bars=ax.bar(range(13,19),v,color=c,width=.75)
    ax.bar_label(bars,padding=3,fontsize=8)
    ax.set(xticks=range(13,19),xlabel='V-arm length (nt)',ylim=(0,max(v)*1.18),ylabel='Records')
    ax.set_title(f'tRNA$^{{{f}}}$  (n = {sum(v):,})',loc='left')
    ax.spines[['top','right']].set_visible(False)
fig.savefig(p/'figure9.png',dpi=300)
