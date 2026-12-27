"""Cross-check manuscript results against archived inputs."""
from pathlib import Path
import csv,collections,re
base=Path(__file__).resolve().parents[1]
D=base/'data'
out=base/'results'
def one(pattern):
    p,=D.glob(pattern)
    return p
def rows(path):
    with path.open() as f:return list(csv.DictReader((l for l in f if not l.startswith('#')),delimiter='\t'))
def save(name,fields,lines):
    with (out/name).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(lines)
def fasta(path):
    a={}
    for block in path.read_text().split('>')[1:]:
        k,*s=block.splitlines()
        assert k not in a
        a[k]=''.join(s).upper().replace('U','T')
    return a
orig=fasta(one('original/01*/*QINSI.fasta'))
exp=fasta(one('expanded/03*/01*/*QINSI.fasta'))
fix=fasta(one('expanded/08*/*fixed97.fasta'))
seq=fasta(one('original/00*/*.fasta'))
seq.update(fasta(one('expanded/02_sequences/Leu_Ser_new_noCCA.fasta')))
assert len(orig)==84 and len(exp)==138 and seq.keys()==exp.keys()==fix.keys()
assert all(fix[k]==s for k,s in orig.items())
assert all(exp[k].replace('-','')==s for k,s in seq.items())
qc={(r['species'],'tRNA'+r['trna_number']):r for r in rows(one('expanded/02_sequences/new*tsv'))}
meta=[]
for k,s in seq.items():
    sp=k.split('|')[0]
    a=dict(x.split('=',1) for x in k.split('|') if '=' in x)
    if 'location' in a:
        coords=list(map(int,re.findall(r'\d+',a['location'])))
        start,end=min(coords),max(coords)
        fields=[sp,k.split('|')[2],a['anticodon'],a['assembly'],a['seqid'],start+1,end,a['strand'],'RefSeq_header']
    elif k in orig: fields=['NA','Prim','NA','NA','NA','NA','NA','NA','model']
    else:
        r=qc[sp,k.split('|')[-1]]
        x,y=int(r['start']),int(r['end'])
        fields=[sp,r['type'],r['anticodon'],'NA',r['seqid'],min(x,y),max(x,y),r['strand'],'tRNAscan_QC']
    meta.append([k,*fields,s,exp[k],fix[k],len(s)-len(fix[k].replace('-',''))])
save('S1.tsv','header species family anticodon assembly accession start_1based end_inclusive strand source input_noCCA alignment94 alignment97 fixed97_nt_lost',meta)
print('Metadata',collections.Counter(r[2] for r in meta),'fixed alignment truncations',[(r[0],r[-1]) for r in meta if r[-1]])
summary=[]
for name,pattern in [('original97','original/23*'),('expanded94','expanded/07*'),('fixed97','expanded/08*/prim_relative')]:
    p=one(pattern)
    ref=rows(p/'prim_reference_sites.tsv')
    for r in rows(p/'paired_prim_divergence_tests.tsv'):
        if r['permutation_FDR']=='NA':continue
        sites=[x for x in ref if x['module']==r['module']]
        n=sum(x['substitution_eligible']=='1' if r['metric']=='substitution' else x['Prim_structural_status']!='ambiguous' for x in sites)
        summary.append([name,r['module'],r['metric'],len(sites),n,*[r[x] for x in ('mean_Leu','mean_Ser','mean_difference_Ser_minus_Leu','permutation_p','permutation_FDR','sign_test_p')]])
save('comparisons.tsv','dataset module metric mapped_sites eligible_sites Leu Ser delta flip_p BH sign_p',summary)
for r in rows(base/'docs/table1_reported.tsv'):
    x,=[x for x in summary if x[0]=='original97' and x[1].split('_')[0]==r['module'] and x[2]==r['metric']]
    assert all(abs(float(x[i])-float(r[k]))<=0.00005001 for i,k in [(5,'Leu'),(6,'Ser'),(9,'FDR')])
print('Table 1 verified')
states={(x['Node'],x['Site']):x for x in rows(one('expanded/05*/*Edge*.state'))}
totals=[0,0,0]
for r in rows(one('expanded/06*/*structural.tsv')):
    u,v=[states[node,r['site']] for node in ('PRIM_MRCA','MODERN_MRCA')]
    assert u['State']==r['Prim_state'] and v['State']==r['Modern_state']
    changed=u['State']!=v['State']
    high=changed and all(max(float(y['p_'+x]) for x in 'ACGT')>=.8 for y in (u,v))
    assert int(r['high_confidence_change'])==high
    totals[0]+=changed
    totals[1]+=high
    totals[2]+=high and r['module']=='V_region'
print('Modal, PP-filtered, V-region',totals)
assert totals==[16,15,8]
for fam in ['Leu','Ser']:
    stats=rows(one('family/05*/'+fam+'_directional*.tsv'))
    high=sum(min(float(x['parent_PP']),float(x['child_PP']))>=.8 for x in stats)
    print(fam,len(stats),high)
    assert (len(stats),high)=={'Leu':(340,242),'Ser':(438,271)}[fam]
def edges(path):
    return {(r['source'],r['target']):float(r['distance']) for r in rows(path)}
raw=edges(one('graph/results/networks/*edges.tsv'))
assert raw==edges(base/'network/results/edges.tsv')
with one('graph/results/tree/*dist.tsv').open() as f:
    mat=csv.reader(f,delimiter='\t')
    ids=next(mat)[1:]
    assert len(set(ids))==len(ids)==1941
    pairs={}
    for i,line in enumerate(mat):
        assert line[0]==ids[i] and len(line)==1942
        for j in range(i+1,len(ids)):
            d=float(line[j+1])
            if d<=.15:pairs[ids[i],ids[j]]=d
assert i==1940 and pairs==raw and len(raw)==52222
assert set(ids)-{n for pair in pairs for n in pair}=={r['node_id'] for r in rows(base/'network/results/absent_from_session.tsv')}
print('Network matches at distance <= 0.15, including 54 isolated records')
for fam in ['Leu','Ser']:
    state={(r['Node'],r['Site']):r for r in rows(one('family/03*/'+fam+'*named*.state'))}
    aln=fasta(one('family/01*/'+fam+'*aligned_DNA.fasta'))
    tip={r['tree_tip']:r['alignment_header'] for r in rows(one('family/05*/'+fam+'_tip*'))}
    for r in rows(one('family/05*/'+fam+'_directional*.tsv')):
        site=r['alignment_site']
        for who,basekey in [('parent','ancestral_state'),('child','descendant_state')]:
            node=r[who]
            if (node,site) in state:
                x=state[node,site]
                assert x['State']==r[basekey] and abs(float(x['p_'+x['State']])-float(r[who+'_PP']))<.00002
            else:
                assert aln[tip.get(node,node)][int(site)-1]==r[basekey],node
    print('Validated endpoints',fam)
