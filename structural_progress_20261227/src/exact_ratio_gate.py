"""For the rational gate from the ratio run, bound f and f+c*m0 over ALL
symmetric X. The quadratic forms are evaluated on a real nonnormalized basis.
The gate is real so real and imaginary symmetric parts have additive scores.
"""
from exact_ratio import *
from exact_ratio import _load_json_strict
from exact_physical_dual import upper_gamma
if not __debug__: raise RuntimeError('run without -O')
def make(A,D):
    B=[A[4*(2*(u//4%2)+u//8)+u%4] for u in range(n)]
    R=mm(tr(A),B)
    L=[[A[i][j]+A[m+i][m+j] for j in range(m)] for i in range(m)]
    H=mm(tr(L),L)
    sol=[]
    for i in range(m):
        for j in range(i,m):
            U=[[0]*m for _ in range(m)]
            U[i][j]=U[j][i]=1
            V=[]
            for a in (0,1):
                for b in (0,1):
                    M=[v[m*b:m*b+m] for v in R[m*a:m*a+m]]
                    V.append(mm(M,U))
            sol.append((U,V,mm(L,U),mm(mm(H,U),H)))
    def ip(A,B):return sum(dot(u,v) for u,v in zip(A,B))
    def entry(q,t):
        X,RX,LX,HXH=q;Y,RY,LY,HYH=t
        r=sum(ip(r0,tr(s0)) for r0,s0 in zip(RX,RY))
        d=ip(X,Y);v=ip(LX,LY);p=ip(X,HYH)
        return (16*D**4*d,16*r,4*D**2*v,2*(4*D**2*v-p))
    return [[entry(q,t) for q in sol] for t in sol]
def verify():
    A,Y,D=build(_load_json_strict('checks/ratio_chart.json'))
    M=make(A,D);assert M==tr(M) and len(M)==36
    g=upper_gamma()
    def test(c,delta):
        q=lcm(lo.denominator,c.denominator,g.denominator,delta.denominator)
        a=int(q*(lo-delta));b=int(4*q*g);u=int(q*c)
        K=[[a*d-q*r-b*v-u*m0 for d,r,v,m0 in row] for row in M]
        return pos(K)
    c=Q(4198711,10**8)
    assert test(c,Q(1,10**11))
    assert not test(Q(4198712,10**8),Q(0))
    print('PASS order 36: f+0.04198711*m0<=s-1e-11 for every complex symmetric X at this real gate',flush=True)
    l=0;h=10**7
    while h-l>1:
        u=(l+h)//2
        if test(Q(0),Q(u,10**10)):l=u
        else:h=u
    assert l>0
    print('PASS fixed-gate uniform deficit at least',Q(l,10**10), 'in units 1e-10',l,flush=True)
if __name__=='__main__':
    verify()

