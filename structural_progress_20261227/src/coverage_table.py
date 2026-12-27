"""Attach exact-check receipts to all logged full-space computations."""
import csv,sys,json,math
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal
from hashlib import sha256
if not __debug__:raise RuntimeError('run without -O')
def entries(path):
    for j,line in enumerate(Path(path).read_text().splitlines(),1):
        if line.strip():yield json.loads(line),f'{path}#{j}'
def above(t):
    return t>5 and ((t-2)*t-17)*t+2>0
def readpermutation(path):
    a,b,c=Path(path).read_text().splitlines()[:3]
    mode,m,neg,sg=map(int,a.split()[:4])
    assert mode==1 and neg==0 and m in range(4,17,2) and sg in (0,1)
    assert sorted(map(int,b.split()))==list(range(2*m))
    r=list(map(Decimal,c.split()));assert len(r)==2*m and all(abs(v)==1 for v in r)
    return 'signed' if sg else 'ordinary'
def run(check=False):
    ref=0.5748151562056305
    prev=math.nextafter(ref,-math.inf)
    assert above(16*Q(ref)-4) and not above(8*(Q(prev)+Q(ref))-4)
    exact={}
    for log in ('four_polar','near0','near1','near_lifts'):
        for t,l in entries('logs/'+log+'.jsonl'):
            f=t['file'];assert f not in exact
            if log=='four_polar':
                assert t['strict'] and t['independent']
                v='four_gate_polar'
            else:
                assert t['certified']=='V+T,V-T < s I'
                v='symmetric_polar'
            exact[f]=(v,l,'strict')
    raw=[];last={}
    for t in 'initial deep sym random joint dense compressed cayley_R cayley_C path_R path_C'.split():
        for z,l in entries('logs/full_'+t+'.jsonl'):
            f=z['file'];assert Path(f).is_file() and 256<=z['N']<=9216
            aid=sha256(Path(f).read_bytes()).hexdigest()
            if f in exact:typ,proof,level=exact[f]
            else:typ=readpermutation(f);proof='STRUCTURE.md';level='non_strict'
            assert z['res']<5e-13
            if typ=='four_gate_polar':assert 'full_dense' in z and z['full_diff']<1e-14
            row=dict(file=f,sha256=aid,physical_record=l,counted=1,N=z['N'],W=z['W'],W_hex=z['W'].hex(),
                W_gt_algebraic=int(above(16*Q(z['W'])-4)),W_gt_rounded=int(z['W']>ref),
                f=z['f'],f_gt_algebraic=int(above(Q(z['f']))),Wcol=z['Wcol'],residual=z['res'],
                unitarity_error=z['unit'],dense_top=z.get('full_dense',''),verification=typ,
                comparison_to_w2=level,proof_record=proof)
            if f in last:
                prior=last[f];prior['counted']=0
                assert prior['sha256']==aid and abs(prior['W']-row['W'])<1e-12
            last[f]=row;raw.append(row)
    assert len(raw)==205 and len(last)==201
    assert set(exact)-set(last)=={'checks/ratio_float.npz'}
    assert sum(a['comparison_to_w2']=='strict' for a in last.values())==187
    assert sum(a['W_gt_algebraic']for a in last.values())==75
    assert sum(a['W_gt_rounded']for a in last.values())==41
    p=Path('checks/physical_coverage.tsv')
    if not check:
        with p.open('w',newline='') as out:
            w=csv.DictWriter(out,fieldnames=list(raw[0]),delimiter='\t',lineterminator='\n')
            w.writeheader();w.writerows(raw)
    with p.open() as f:
        got=list(csv.DictReader(f,delimiter='\t'))
        assert got==[{k:str(v) for k,v in a.items()} for a in raw]
    print('PASS 205 raw rows, 201 distinct paths, 187 strict polar, 14 permutation theorem')
    for label,records in [('raw',raw),('counted',list(last.values()))]:
        print(label,'W above algebraic, W above rounded, f above algebraic',
            *[sum(a[key] for a in records) for key in ('W_gt_algebraic','W_gt_rounded','f_gt_algebraic')])
    print('PASS exact binary comparisons, source hashes, dense checks and receipts')
if __name__=='__main__':run('--check' in sys.argv[1:])
