"""Scalar corollaries of three verified physical supports, rational only."""
from fractions import Fraction as Q
from math import isqrt
from phase_support import plane,lo,show,_load_json_strict,Path
if not __debug__:raise RuntimeError('run without -O')
def main():
    U=plane('vhi','3/1000000',Q(1,2),1,0)
    L=plane('vlo','3/2000000',Q(4,5),-1,0)
    z=_load_json_strict('checks/moment_ev92.json')
    assert z['coef']==[10**6,4600000,0] and z['more']==[0,0,0,-2500000]
    T=Q(z['T'],z['unit'])+8*Q(1,10**5)
    assert T==Q('7.2972993') and z['unit']==10**11
    log=Path('logs/exact_moment_ev92.log').read_text()
    assert 'PASS uniform moment support '+str(T)+' ceil' in log and 'err 1/100000' in log
    g=Q(5,2);c=Q(23,25);h=T-g*c*c
    interval=lambda b:(4*b/5-L,U-b/2)
    f0=Q('5.1858')
    for y in interval(f0):assert h+g*(y-c)**2<f0
    print('PASS f <',f0,'+ 5/2 VarE; base',h)
    vl,vu=interval(lo)
    assert 0<vl<vu<1
    d=(lo-h)/g
    v=d-max((y-c)**2 for y in (vl,vu))
    width=Q(isqrt(int(4*v*10**20)),10**10)
    assert 0<width**2<=4*v
    show('variance lower',v,False,9)
    print('PASS diameter >',int(width*10**10),'* 1e-10')
    # Var <= (lambda_max-v)(v-lambda_min) <= (1-v)(v-lambda_min).
    def m(a):return a-(d-(a-c)**2)/(1-a)
    def M(a):return a+(d-(a-c)**2)/a
    assert (1-c)**2-d>0 and c*c-d>0  # monotonic rational functions
    show('minimum spectral value',m(vu),True,9)
    show('maximum spectral value',M(vl),False,9)
    print('PASS positive transmission dispersion and spectral endpoints')
if __name__=='__main__':main()
