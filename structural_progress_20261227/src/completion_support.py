"""Rational arithmetic for the error-completion bound, no numerical dependencies."""
from port_certificate import lo,hi
from fractions import Fraction as Q
from math import isqrt
if not __debug__:raise RuntimeError('run without -O')
def up(x):return Q(isqrt(int(x*10**18))+1,10**9)
def main():
    t=Q('0.65954068');v=Q('0.88677');m=Q('0.17608');e=Q(1,6)
    g=4/(hi-1);G=4/(lo-1)
    # For R = u I + 8 P - c Q, projections with P Q P=P/4 and Q P Q=Q/4,
    # compression yields an upper bound for squared R after the scalar shift u.
    # R0²=(8-c) R0 + 6c I on the joint span of the two projection images.
    # On the common kernel the same RHS is positive.
    B=0;B0=[];lambda0=Q(23,20)
    for a,c in [(4*(hi-1)-4*g-2*e,8*g),(4*(hi-1),8*g+4*e)]:
        mu=4*t-c*v
        # coefficient a and c taken to bound the two actual PSD operators above,
        # in Loewner order, so their weighted Frobenius norms are bounded above.
        assert a>c>0 and 2*a+8-c>0
        var=a*a+(2*a+8-c)*mu+6*c
        assert var>0
        d=up(var);B+=d;B0.append(d)
        print('coeff squared and norm upper times 1e9',int(var*10**9)+1,int(d*10**9),flush=True)
    A=up(Q(3))*B;D=3*(16*hi-8-16*g-6*e)
    print('conditional linear, universal quadratic upper times 1e9',int(A*10**9)+1,int(D*10**9)+1,flush=True)
    L=up(Q(3))*(8*(hi-1)-4*g-2*e+16)
    print('universal linear upper times 1e9',int(L*10**9)+1,flush=True)
    assert D<177 and L<79
    for n in [240,245,250,260,265]:
        print('denominator',n,'works',A/n+D*m/n**2<e,flush=True)
    assert A/260+D*m/260**2<e
    a=up(Q(3))*(lambda0*B0[0]+B0[1]/lambda0)
    b=3*((4*hi-2-8*g-2*e)*lambda0**2+(8*hi-4-8*g-4*e)+(4*hi-2)/lambda0**2)
    print('balanced linear and quadratic upper times 1e9',int(a*10**9)+1,int(b*10**9)+1,flush=True)
    assert a<Q('39.81') and b<174 and Q('39.81')/240+174*m/240**2<e
    assert A<Q('40.2') and Q('40.2')/245+177*m/245**2<e
    print('PASS rejection threshold q <= m0 / 240 outside the zero case')
    print('PASS completion constants')
if __name__=='__main__':main()

