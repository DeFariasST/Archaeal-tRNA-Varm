"""Export the archived network using only the Python standard library."""
from pathlib import Path
import csv, zipfile, io, collections, xml.etree.ElementTree as ET
base=Path(__file__).resolve().parents[1]
src=base/'data/original'
out=base/'results'
out.mkdir(exist_ok=True)
def write(name,header,rows):
    with (out/(name+'.tsv')).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)
def check(ok):
    if not ok: raise ValueError('Input consistency check failed')
def read(name):
    with (src/('Leu_Ser_combined_'+name+'.tsv')).open(encoding='utf8') as f:
        return list(csv.DictReader(f,delimiter='\t'))
ann=read('nodes_annot')
ids=[r['new_id'] for r in read('evol_nodes')]
seq={r['node_id']:r['seq'] for r in ann}
check(len(seq)==len(ann)==len(ids) and set(seq)==set(ids))
z=zipfile.ZipFile(src/'LeuSerZachnetwork.cys')
def member(keyword,suffix):
    path,=[f for f in z.namelist() if keyword in f and f.endswith(suffix)]
    return z.read(path)
def table(kind,scope):
    rows=csv.reader(io.StringIO(member(('3166-' if scope=='SHARED_ATTRS' else '3234-')+'Leu_Ser_combined_evol_edges.tsv/'+scope,'+'+kind+'.cytable').decode()))
    next(rows)
    header=next(rows)
    for _ in range(3): next(rows)
    data={}
    for row in rows:
        check(len(header)==len(row) and row[0] not in data)
        data[row[0]]=dict(zip(header,row))
    return data
ns=table('node','SHARED_ATTRS')
nl=table('node','LOCAL_ATTRS')
es=table('edge','SHARED_ATTRS')
el=table('edge','LOCAL_ATTRS')
graph=ET.fromstring(member('/networks/','.xgmml'))
nodes={n.get('id'):n.get('label') for n in graph.iterfind('.//{*}node')}
edges=list(graph.iterfind('.//{*}edge'))
check(nodes.keys()==ns.keys()==nl.keys() and len(set(nodes.values()))==len(nodes))
check(len(edges)==len(es)==len(el) and {e.get('id') for e in edges}==es.keys()==el.keys())
for k,n in nodes.items():
    check(n==ns[k]['shared name']==nl[k]['name'] and seq[n]==ns[k]['seq'])
missing=sorted(set(seq)-set(nodes.values()))
write('absent_from_session',['node_id','seq'],((n,seq[n]) for n in missing))
adj={n:set() for n in nodes.values()}
records=[]
counts=collections.Counter()
for e in edges:
    k=e.get('id')
    a,b=nodes[e.get('source')],nodes[e.get('target')]
    check(a!=b and b not in adj[a])
    adj[a].add(b)
    adj[b].add(a)
    counts['-'.join(sorted([a[:3],b[:3]]))]+=1
    records.append([a,b,es[k]['distance'],el[k]['EdgeBetweenness'],k,e.get('{http://www.cytoscape.org}directed')])
write('edges',['source','target','distance','EdgeBetweenness','edge_suid','cy_directed'],sorted(records))
comp={}
for n in sorted(adj,key=lambda x:(-len(adj[x]),x)):
    if n in comp: continue
    todo=[n]
    while todo:
        x=todo.pop()
        if x in comp: continue
        comp[x]=n
        todo.extend(adj[x]-comp.keys())
groups=collections.Counter(comp.values())
labels={n:i for i,(n,size) in enumerate(groups.most_common(),1)}
fields=sorted(set(next(iter(nl.values())))-{'name','selected','SUID'})
for k,n in nodes.items(): check(len(adj[n])==int(nl[k]['Degree']))
write('nodes',['node_id','family','seq','node_suid','component']+fields,sorted([n,n[:3],seq[n],k,labels[comp[n]]]+[nl[k][f] for f in fields] for k,n in nodes.items()))
write('components',['component','Leu','Ser','total'],([labels[n],sum(x.startswith('Leu_') and c==n for x,c in comp.items()),sum(x.startswith('Ser_') and c==n for x,c in comp.items()),size] for n,size in groups.most_common()))
for filename,dataset in [('all_records',seq),('network',adj)]:
    (out/(filename+'.fasta')).write_text(''.join('>'+n+'\n'+seq[n]+'\n' for n in sorted(dataset)),encoding='utf8')
print(len(seq),len(nodes),len(edges),counts,len(groups),collections.Counter(n[:3] for n in missing),set(r[-1] for r in records),min(float(r[2]) for r in records),max(float(r[2]) for r in records))
write('Leu_Ser_links',['source','target','distance','EdgeBetweenness','edge_suid','cy_directed'],sorted(r for r in records if r[0][:3]!=r[1][:3]))
write('inventory',['family','input_records','session_nodes','absent_from_session'],([f]+[sum(n.startswith(f+'_') for n in d) for d in (seq,adj,missing)] for f in ['Leu','Ser']))
