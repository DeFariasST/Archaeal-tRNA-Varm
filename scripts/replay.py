"""Replay recovered analysis scripts in disposable working directories."""
import tempfile,shutil,subprocess,sys,os,csv,math
from pathlib import Path
root=Path(__file__).resolve().parents[1]
reader="""from types import SimpleNamespace
class SeqIO:
    @staticmethod
    def parse(path,fmt):
        for block in Path(path).read_text().split('>')[1:]:
            name,*lines=block.strip().splitlines()
            yield SimpleNamespace(id=name.split()[0],description=name,seq=''.join(lines))
"""
def run(script,cwd):
    path=cwd/script
    text=path.read_text().replace('from Bio import SeqIO',reader).replace('Path.home() / "bioinfo" / "Varmnew_expanded"','Path.cwd()')
    path.write_text(text)
    subprocess.run([sys.executable,str(path)],cwd=cwd,check=True,stdout=subprocess.DEVNULL)
def verify(ref,out):
    def parse(p):
        with p.open() as f:return list(csv.reader(f,delimiter='\t'))
    a,b=parse(ref),parse(out)
    assert len(a)==len(b),ref
    for x,y in zip(a,b):
        assert len(x)==len(y)
        for u,v in zip(x,y):
            if u!=v:assert math.isclose(float(u),float(v),abs_tol=1e-9), (ref,u,v)
    print('Verified',ref.name,len(a)-1,flush=True)
with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    for case in ['original','expanded']:
        shutil.copytree(root/'data'/case,t/case)
    for case,sub in [('original','23_prim_leu_ser_divergence'),('expanded','07_prim_leu_ser_divergence'),('expanded','08_fixed_backbone_sensitivity/prim_relative')]:
        wd=t/case
        output=wd/sub
        for file in output.glob('*.tsv'):file.unlink()
        for file in sorted(output.glob('0[12]*.py')):run(file,wd)
        for ref in sorted((root/'data'/case/sub).glob('*.tsv')):verify(ref,output/ref.name)
    wd=t/'expanded'
    sub=Path('09_manuscript_revision/10_lineage_v_concordance')
    for f in (wd/sub/'results').glob('*.tsv'):f.unlink()
    for name in ('analyze_varm_lineage','conditional_permanova'):run(sub/'scripts'/(name+'.py'),wd)
    for ref in sorted((root/'data/expanded'/sub/'results').glob('*.tsv')):verify(ref,wd/sub/'results'/ref.name)
