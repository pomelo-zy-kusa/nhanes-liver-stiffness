"""Rebuild from six CDC files in a new output folder. No network requests."""
import argparse, csv, hashlib, math, os, shutil, subprocess, sys, tempfile
from pathlib import Path
if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
    raise RuntimeError('Python assertions must be enabled')
root=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--data', type=Path, default=root/'data')
p.add_argument('--r',action='store_true',help='Also run the R survey verification')
p.add_argument('--no-figures', action='store_true')
args=p.parse_args()
inputs=[]
for line in (root/'analysis/hashes.txt').read_text().splitlines():
    digest,name=line.split()
    src=args.data/Path(name).name
    if not src.is_file() or hashlib.sha256(src.read_bytes()).hexdigest()!=digest:
        sys.exit(f'Missing file or checksum mismatch: {src}. See README.md.')
    inputs.append(src)
assert len(inputs)==6
run=Path(tempfile.mkdtemp(prefix='results-',dir=root))
print('Results:',run,flush=True)
(run/'data').mkdir()
try:
    for src in inputs:shutil.copyfile(src,run/'data'/src.name)
    for folder in ['analysis','checks','rcheck']:
        shutil.copytree(root/folder,run/folder,ignore=shutil.ignore_patterns('__pycache__','session.txt'))
    def execute(folder,file,exe=sys.executable):
        subprocess.run([exe,file],cwd=run/folder,check=True)
    execute('analysis','analysis.py')
    execute('analysis','sensitivity.py')
    execute('checks','verify.py')
    total=0
    for f in sorted((root/'expected').glob('*.csv')):
        other=run/('checks' if f.name=='verification.csv' else 'analysis')/f.name
        with f.open() as a,other.open() as b:
            A,B=list(csv.reader(a)),list(csv.reader(b))
        assert A[0]==B[0] and len(A)==len(B),f.name
        total+=len(A)-1
        for i,(x,y) in enumerate(zip(A,B)):
            assert len(x)==len(y)
            for u,v in zip(x,y):
                if u!=v:assert math.isclose(float(u),float(v),rel_tol=0,abs_tol=1e-7),(f.name,i,u,v)
        print(f.name,len(A)-1)
    assert total==368
    if not args.no_figures:execute('checks','figures.py')
    if args.r:execute('rcheck','verify_survey.R','Rscript')
    print('Verified',total,'rows')
finally:
    shutil.rmtree(run/'data')
