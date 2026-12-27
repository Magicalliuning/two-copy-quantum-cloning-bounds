"""Certify a common kernel on the three exact multiplier tuples.
A rank test on a *positive sum*, independent of any numerical eigenspaces.
"""
from math import lcm
from fractions import Fraction as Q
from pathlib import Path
from exact_phase import _load_json_strict
from exact_split import check as pivot
import json,sys
if not __debug__:raise RuntimeError('assertions required')
def mix(z,u):
    e=(Q(*z['eta'])+Q(*u['eta']))/2
    d=lcm(z['den'],u['den'])
    a,b=d//z['den'],d//u['den']
    def add(x,y):
        if type(x)==int:
            assert type(y)==int
            return a*x+b*y
        assert type(x)==type(y)==list
        return [add(i,j) for i,j in zip(x,y,strict=True)]
    t={k:add(z[k],u[k]) for k in ('P','Q','L','U','X')}
    t.update(den=2*d,eta=[e.numerator,e.denominator])
    return t
def main():
    a,b,c=[_load_json_strict('checks/split_k_'+t+'.json') for t in ('1_6','89_500','3561_20000')]
    assert [Q(*o['eta']) for o in (a,b,c)]==[Q(1,6),Q(89,500),Q(3561,20000)]
    m=mix(b,c)
    assert Q(*m['eta'])==Q(7121,40000)
    f=Path('checks/split_midpoint.json')
    if '--write' in sys.argv and not f.exists():
        f.write_text(json.dumps(m,separators=(',',':'))+'\n')
    assert _load_json_strict(f)==m
    R=[]
    for tag,z in [('low',b),('high',c),('midpoint',m)]:
        q=pivot(z,False)
        print(tag,Q(*z['eta']),'denominator bits',z['den'].bit_length(),q,flush=True)
        R.append(q)
    assert R[0]==R[1]==R[2]
    assert list(R[0].values())==[40,40,14,22,18,15,22,23,22]
    print('PASS common kernels of all nine forms at 89/500 and 3561/20000 by exact midpoint ranks',flush=True)
    print('PASS equality at 3561/20000 forces equality at 89/500 and m0=0',flush=True)
if __name__=='__main__':main()
