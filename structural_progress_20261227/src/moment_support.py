"""Exact consequences of the phase envelopes in PHASE_BOUND and MOMENTS."""
from fractions import Fraction as Q
from pathlib import Path
from port_certificate import lo,hi
from phase_support import plane,show
from exact_phase import _load_json_strict
if not __debug__:raise RuntimeError('run without -O')
def bound(tag,a,b):
    z=_load_json_strict(Path('checks/moment_'+tag+'.json'))
    assert z['unit']==10**11 and z['coef']==[10**6,0,0]
    assert z['more']==[a*10**6,b*10**6,0,0]
    ub=Q(z['T'],z['unit'])+8*Q(1,200000)
    log=Path('logs/exact_moment_'+tag+'.log').read_text()
    assert 'PASS uniform moment support '+str(ub)+' ceil' in log and 'err 1/200000' in log
    print(tag,'bound',ub)
    return ub
def main():
    t_hi=(bound('thi',Q('.15'),0)-lo)/Q('.15')
    t_lo=(lo-bound('tlo',Q('-.11'),0))/Q('.11')
    t_18=(lo-bound('t18',Q('-.18'),0))/Q('.18')
    v25=bound('v25',Q('.25'),Q('-.45'))
    h=plane('vhi','3/1000000',Q(1,2),1,0)
    v_upper=h-lo/2
    r_lower=lo-16*v_upper/(lo-1)
    d=(2-r_lower)/4
    assert Q('.158')<t_lo<t_18 and Q('.1786')<t_18<Q('.37')<t_hi<Q('.660')
    assert d<Q('.10697')
    def A(t):return (lo-v25+Q('.25')*t)/Q('.45')-t*t
    def B(t):return t*(1-t)-d
    cases=[A(t_18),A(Q('.37')),B(Q('.37')),B(t_hi)]
    lower=min(cases)
    for label,v,u in [('t_lo',t_lo,False),('t_18',t_18,False),('t_hi',t_hi,True),('d',d,True),('u',lower,False)]:
        show(label,v,u,8)
    print('piecewise lower bounds for u, floor(1e9*value)',[int(x*10**9) for x in cases])
    assert lower>Q('.0873') and 4*lower>Q('.59')**2
    # max spectral mass needed below the singlet cap 2
    lambda_min=t_hi-lower/(2-t_hi)
    assert 0<lower<1 and t_hi<1 and lambda_min<Q('.595')
    show('minimum eigenvalue',lambda_min,True,6)
    print('PASS t, centered second moment, spectral diameter, minimum eigenvalue')
if __name__=='__main__':main()

