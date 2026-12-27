"""Exact spectral consequences of the two conditional certificates.
Depends on the indicated T+8 epsilon inequalities in exact_localizer.py."""
from exact_localizer import matrix,pos,unit
from exact_phase import _load_json_strict
from port_certificate import lo
from fractions import Fraction as Q
from math import isqrt
if not __debug__:raise RuntimeError('run without -O')
def norm_bound(v):
    M=matrix(v)
    le=0;ri=max(sum(abs(m) for m in M[i*8:i*8+8]) for i in range(8))+1000
    def pd(k):
        return pos([[k*(i==j)-M[8*i+j] for j in range(8)] for i in range(8)])
    assert pd(ri)
    while ri>le+1:
        m=(le+ri)//2
        if pd(m):ri=m
        else:le=m
    assert pd(ri)
    return Q(ri,unit)
def floor(q,n=8):
    m=q.numerator*10**n//q.denominator
    return f'{m//10**n}.{m%10**n:0{n}d}'
def ceil(q,n=8):
    return floor(-((-q*10**n)//1)*Q(1,10**n),n)
limits=[]
for tag,ab,opp,bd in [('hi93',[930000,-1000000,0],Q(107,100),Q(51963918,10**7)),('lo32',[-320000,1000000,0],Q(32,100),Q(51957185,10**7))]:
    z=_load_json_strict('checks/loc_'+tag+'.json')
    assert z['ineq']==ab==z['more'] and z['unit']==unit and z['coef']==[10**6,0,0]
    T=Q(z['T'],unit)+8*Q(1,10**5)
    assert T==bd<lo
    A,B=(norm_bound(z['loc'][i:i+4]) for i in (0,4))
    d=(lo-T)/(2*(A+B));a=abs(Q(ab[0],10**6));y=a-Q(ab[1],10**6)*d
    limits.append(y)
    print(tag,'M upper',ceil(A,11),ceil(B,11),'sum x2 Y_- lower',floor(d),'mass lower',floor(d/opp),'spectral extreme',('>' + floor(y) if ab[1]<0 else '<'+ceil(y)),flush=True)
print('PASS diameter >',floor(limits[0]-limits[1]))

