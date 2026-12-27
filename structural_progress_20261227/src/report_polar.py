"""Cross-check inclusive full-space logs against all exact upper checks."""
import json,sys
from fractions import Fraction
from math import nextafter,inf
from decimal import Decimal,getcontext
from pathlib import Path
from collections import Counter
getcontext().prec=65
def read(f):
    return [json.loads(l) for l in Path(f).read_text().splitlines() if l.strip()]
def uniq(seq):
    D={}
    for t in seq:
        assert t['file'] not in D,t['file']
        D[t['file']]=t
    return D
def main():
    D={}
    names='initial deep sym random joint dense compressed cayley_R cayley_C path_R path_C'.split()
    for nm in names:
        for o in read('logs/full_'+nm+'.jsonl'): D[o['file']]=o
    assert len(D)==201
    P=uniq(read('logs/four_polar.jsonl'))
    assert len(P)==23 and all(x['strict'] and x['independent'] for x in P.values())
    Q=uniq([z for k in ('0','1','_lifts') for z in read('logs/near'+k+'.jsonl')])
    assert len(Q)==165,len(Q)
    for n,z in Q.items():
        assert 'error' not in z and z['certified']=='V+T,V-T < s I' and len(z['min_pivot_log2'])==4,n
    assert not set(Q)&set(P)
    L=set(Q)|set(P)
    assert L-set(D)=={'checks/ratio_float.npz'},L-set(D)
    perm=set(D)-L
    assert len(perm)==14
    for name in perm:
        with open(name) as f:
            mode,m,neg,sign=map(int,f.readline().split()[:4])
            w=[int(y) for y in f.readline().split()]
            u=[Decimal(y) for y in f.readline().split()]
        assert mode==1 and neg==0 and m in range(4,17,2) and sign in (0,1)
        assert sorted(w)==list(range(2*m)) and len(u)==2*m and all(abs(y)==1 for y in u)
    s=Decimal('5.197042499290087486234295')
    w=(4+s)/16
    def group(name):
        if name in P:return 'four'
        if name in perm:return 'permutation'
        if name.startswith('checks/family'):return 'rotated'
        if name.startswith('checks/lift'):return 'lift'
        return Path(name).stem.split('_')[0]
    def above(v):
        t=16*Fraction.from_float(v)-4
        if t<=5:return False
        return t**3-2*t*t-17*t+2>0
    wb=float(w)
    assert above(wb) and not above(nextafter(wb,-inf))
    positive=[z for z in D.values() if above(z['W'])]
    assert len(positive)==75 and sum(z['W']==wb for z in positive)==34
    summary=dict(physical=len(D),upper_strict=len(set(D)&L),permutation=len(perm),extra=sorted(L-set(D)),maxW=max(D.values(),key=lambda z:z['W']),above_by_rounding=len(positive),above_rounded_double=sum(z['W']>float(w) for z in D.values()),above_by_type=dict(Counter(group(z['file']) for z in positive)))
    info={}
    for typ in sorted(set(map(group,D))):
        rows=[z for n,z in D.items() if group(n)==typ]
        rec=dict(samples=len(rows),nmax=max(z['N'] for z in rows),W=max(z['W'] for z in rows),positive=sum(above(z['W']) for z in rows),maximum_unitarity=max(z['unit'] for z in rows))
        info[typ]=rec
    summary['groups']=info
    print(json.dumps(summary,indent=2),flush=True)
    Path('checks/polar_stats.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('PASS 201/201 physical-space records covered by exact polar check or block theorem, plus one added gate',flush=True)
if __name__=='__main__':
    assert __debug__
    main()

