if not __debug__: raise RuntimeError('run without -O')
"""Exact arithmetic for the intersection of three verified phase half-spaces."""
from pathlib import Path
from port_certificate import lo,hi
from fractions import Fraction as Q
import json
def _load_json_strict(path):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    def _no_bool(obj):
        if isinstance(obj,bool): raise ValueError('unexpected JSON bool')
        if isinstance(obj,dict):
            for v in obj.values(): _no_bool(v)
        elif isinstance(obj,list):
            for v in obj: _no_bool(v)
    data=json.loads(Path(path).read_text(encoding='utf-8'),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
    _no_bool(data)
    return data
def plane(tag,e,a,c,d):
    m=_load_json_strict(Path('checks/phase_'+tag+'.json'))
    assert type(m) is dict and type(m['unit']) is int and m['unit']==10**11
    assert type(m['T']) is int and type(m['coef']) is list and all(type(v) is int for v in m['coef'])
    assert m['coef']==[z*10**6 for z in (a,c,d)]
    v=Q(m['T'],m['unit'])+8*Q(e)
    log=Path('logs/exact_phase_'+tag+'.log').read_text()
    assert 'PASS verified uniform' in log and 'bound '+str(v)+' ceil' in log
    assert 'err '+e in log
    print(tag,'bound',v)
    return v
def show(label,v,upper,places=5):
    q=10**places;val=(v*q).__floor__()+int(upper)
    assert (Q(val,q)>v if upper else Q(val,q)<v)
    print(label,'<' if upper else '>',str(val//q)+'.'+str(val%q).zfill(places),'(floor 1e-13)',(v*10**13).__floor__())
if __name__=='__main__':
    assert __debug__
    a=Q(1,2);b=Q(4,5);d=Q(3,2)
    vplus=plane('vhi','3/1000000',a,1,0)
    vminus=plane('vlo','3/2000000',b,-1,0)
    m=plane('mhi','3/1000000',d,0,1)
    top=plane('final','3/2000000',1,0,0)
    g0,g1=4/(hi-1),4/(lo-1)
    vl=b*lo-vminus;vu=vplus-a*lo
    assert 4*b*g0>1 and 0<vl<vu<1
    rl=lo-4*g1*vu;ru=lo-4*g0*vl
    for v,x,y in [('v',vl,0),('v',vu,1),('r',rl,0),('r',ru,1),('m0',m-d*lo,1)]:show(v,x,y)
    show('gap above s',top-lo,1,7)
    print('PASS support-plane intersection')

