"""Prove that no test axis suffices for the rational nonzero-loss sample."""
from exact_ratio import *
from exact_ratio import _load_json_strict
if not __debug__: raise RuntimeError('run without -O')
def ipr(H,J):return sum(dot(a,b) for a,b in zip(H,tr(J)))
def verify(U,Y,E,r):
    data=_load_json_strict('checks/ratio_abs.json')
    q=data['q'];P=data['P']
    assert type(q)==int and q>0
    matrix(P,8)
    assert P==tr(P) and pos(P) and pos(plus(mm(P,P),mm(Y,Y),-q*q))
    print('PASS positive upper matrix for absolute Y and positive square difference')
    B,_,_,_=scores(U,Y,E)
    R=mm(tr(U),B)
    def block(a,b):
        return [v[8*b:8*b+8] for v in R[8*a:8*a+8]]
    A,H,J,D=block(0,0),block(0,1),block(1,0),block(1,1)
    T0,X,Y0,Z=[mm(P,t) for t in [plus(A,D),plus(H,J),plus(H,J,-1),plus(A,D,-1)]]
    L=2*q*q*E**4*norm2(Y)
    G=[[ipr(X,X),0,ipr(X,Z)],[0,-ipr(Y0,Y0),0],[ipr(Z,X),0,ipr(Z,Z)]]
    assert G==tr(G)
    def test(delta):
        c=(r-delta)*L-ipr(T0,T0)
        K=[[c.numerator*int(i==j)-v*c.denominator for j,v in enumerate(a)] for i,a in enumerate(G)]
        return pos(K)
    assert test(Q(19,100))
    assert test(Q(3684,10000))
    assert not test(Q(3685,10000))
    print('negative control: larger proposed gap of 0.3685 not certified')
    print('PASS for every common axis r-rdiag>0.3684')
if __name__=='__main__':
    U,Y,d=build(_load_json_strict('checks/ratio_chart.json'))
    verify(U,Y,d,limits(U,Y,d)[1])

