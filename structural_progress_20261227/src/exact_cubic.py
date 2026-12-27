"""Integer coefficients in Z[s]/(s^3-2s^2-17s+2). Zero floating point.
Coordinate check of a 256-component eigenvector for the real physical Bell projectors.
"""
from itertools import product
from collections import Counter
from functools import reduce
zero=(0,0,0);one=(1,0,0)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def times(c,x):return tuple(c*a for a in x)
def sub(x,y):return add(x,times(-1,y))
def by_s(x):
    a,b,c=x
    return (-2*c,a+17*c,b+2*c)
def mul(x,y):return add(times(x[0],y),add(times(x[1],by_s(y)),times(x[2],by_s(by_s(y)))))
def total(xs):return reduce(add,xs,zero)
s=(0,1,0); k=(17,2,-1);g4=(-18,-1,1)
assert by_s(k)==times(2,one) and sub(by_s(g4),g4)==times(16,one)
assert add(one,add(k,g4))==s
p=[0,5,1,3,4,2,6,7]
swap=lambda v:4*(v//2%2)+2*(v//4)+(v%2)
def phys(i,j,a,b):return ((2*i+j)*8+a)*8+b
def isometries(perm):
    a=[];b=[];P=[];Q=[]
    for u,v,e,f in product(range(2),repeat=4):
        a.append([phys(i,j,4*i+2*j+e,4*u+2*v+f) for i,j in product(range(2),repeat=2)])
        b.append([phys(i,j,4*u+2*v+e,4*i+2*j+f) for i,j in product(range(2),repeat=2)])
    for r,t in product(range(4),repeat=2):
        P.append([phys(i,j,perm[4*i+r],swap(perm[4*j+t])) for i,j in product(range(2),repeat=2)])
        Q.append([phys(i,j,swap(perm[4*j+r]),perm[4*i+t]) for i,j in product(range(2),repeat=2)])
    for family in [a,b,P,Q]:
        assert len(family)==16 and len(set(sum(family,[])))==64
    return a,b,P,Q
def check(perm=p,kk=k,gg=g4):
    a,b,P,Q=isometries(perm)
    x=[zero]*16;y=[zero]*16
    x[0]=x[15]=times(4,one);x[5]=times(4,kk)
    y[0]=y[15]=gg
    # All four insertion matrices below have entries 1 (that is, twice a Bell isometry).
    # x=4 diag(1,k,0,1), y=4 gamma times the two endpoint coordinates.
    psi=[zero]*256
    def insert(A,X,w):
        for row,t in zip(A,X):
            for i in row:w[i]=add(w[i],t)
    def pull(A,w):return [total(w[j] for j in row) for row in A]
    for F,Z in ((a,y),(b,y),(P,x),(Q,x)):insert(F,Z,psi)
    assert total(mul(z,z) for z in psi)!=zero
    out=[zero]*256
    for F in [a,b,P,Q]:insert(F,pull(F,psi),out)
    residual=[sub(r,add(times(4,z),by_s(z))) for r,z in zip(out,psi)]
    return sum(y!=zero for y in residual),sum(z!=zero for z in psi)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    errors,support=check()
    print('integer algebra: s*k=2; (s-1)*4gamma=16; 1+k+4gamma=s')
    print('N=256, support=',support,'nonzero coordinates of [16M-(4+s)I]psi=',errors)
    assert errors==0
    bad=p.copy();bad[0],bad[5]=bad[5],bad[0]
    for err in (check(kk=add(k,one))[0],check(gg=add(g4,one))[0],check(perm=bad)[0]):
        print('tamper nonzero rows',err)
        assert err>0
    print('PASS exact physical eigenpair and 3 negative controls')
