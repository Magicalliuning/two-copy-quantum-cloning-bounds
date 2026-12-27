"""A three-axis example using Gaussian integers only. No floating point."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("run without -O")
zero=(0,0);one=(1,0)
def star(a):return (a[0],-a[1])
def prod(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(k,a):return k*a[0],k*a[1]
def t(A):return [list(v) for v in zip(*A,strict=True)]
def adj(A):return [[star(z) for z in row] for row in t(A)]
def mul(A,B):
    assert len(A[0])==len(B)
    T=t(B)
    def bil(a,b):
        x=y=0
        for (r,s),(u,v) in zip(a,b,strict=True):
            x+=r*u-s*v;y+=s*u+r*v
        return x,y
    return [[bil(a,b) for b in T] for a in A]
def eye(n,d=1):
    return [[(d*int(i==j),0) for j in range(n)] for i in range(n)]
def norm2(A):return sum(x*x+y*y for a in A for x,y in a)
def det(M):
    (a,b,c),(d,e,f),(g,h,i)=M
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def direct(v):
    (a,b),(c,d)=v
    return [2*(a*c+b*d),2*(a*d-b*c),a*a+b*b-c*c-d*d]
def floor(q):return q.numerator//q.denominator
def small(q):return str(floor(10**12*q))+' * 10^(-12)'
def build(mal=0):
    bases=[(((5,0),zero),(zero,(5,0))),(((3,0),(4,0)),((-4,0),(3,0))),
           (((3,0),(0,4)),((0,4),(3,0)))]
    if mal==1:bases[2]=bases[1]
    n=9;p=6
    a=[[zero for _ in range(2*n)]for _ in range(4*p)]
    for j,B in enumerate(bases):
        assert mul(B,adj(B))==eye(2,25)
        for e in (0,1):
            u,v=B[e],B[1-e]
            for b in (0,1):
                for c in (0,1):
                    i=(2*b+c)*p+2*j+e
                    a[i][b*n+3*j+e]=scale(25,u[c])
                    for l in (0,1):
                        a[i][l*n+3*j+2]=prod(prod(u[b],v[c]),star(v[l]))
    if mal==2:a[0][0]=zero
    def sw(i):return p*(2*((i//p)%2)+i//(2*p))+i%p
    c,d,u=999999,2000,1000001
    if mal==3:c-=1
    assert c*c+d*d==u*u
    D=125*u
    A=[[add(scale(c,z),prod((0,d),y)) for z,y in zip(row,a[sw(i)])] for i,row in enumerate(a)]
    assert mul(adj(A),A)==eye(2*n,D*D)
    R=mul(adj(A),[A[sw(i)] for i in range(len(A))])
    assert mul(R,R)==eye(2*n,D**4)
    def pt(A):
        return [[A[(i//n)*n+j%n][(j//n)*n+i%n] for j in range(2*n)] for i in range(2*n)]
    assert R==pt(R)==adj(R)
    K=[[add(A[i][j],A[i+2*p][j+n]) for j in range(n)] for i in range(2*p)]
    E=mul(adj(K),K)
    for i in range(2*n):
        for j in range(2*n):
            if (i%n)//3!=(j%n)//3:assert R[i][j]==zero and E[i%n][j%n]==zero
    mu=Q(4*c*c+d*d,4*u*u)
    assert 0<mu<1
    spin=[];directions=[]
    for j in range(3):
        h=3*j
        for i in range(n):
            row=add(E[i][h],scale(-1,E[i][h+1]))
            assert row==((4*c*c+d*d)*125**2*(int(i==h)-int(i==h+1)),0)
        spin.append(direct([K[2*j][h],K[p+2*j][h]]))
        B=[[R[r*n+h][s*n+h] for s in (0,1)] for r in (0,1)]
        assert B==adj(B)
        directions.append([2*B[0][1][0],-2*B[0][1][1],B[0][0][0]-B[1][1][0]])
    assert det(spin)!=0 and det(directions)!=0
    x=[[(1+(50000 if i%3==2 else 130000)*int(i==j),0) for j in range(n)] for i in range(n)]
    X=[[x[i%n][j%n] if i//n==j//n else zero for j in range(2*n)] for i in range(2*n)]
    rho=mul(x,x);assert all(rho[i][j][0]>0 for i in range(n) for j in range(n))
    w=norm2(x);Y=mul(R,X);W=pt(Y)
    r=Q(sum(prod(star(a),b)[0] for row,z in zip(Y,W) for a,b in zip(row,z)),w*D**4)
    Z=mul(K,x)
    v=Q(norm2(Z),w*(2*D)**2)
    m0=2*(v-Q(norm2(mul(Z,t(K))),w*(2*D)**4))
    l=Q('5.19704249929008748');h=Q('5.19704249929008749')
    def cubic(z):return (z*z-2*z-17)*z+2
    assert 5<l<h<6 and cubic(l)<0<cubic(h)
    lo=l-r-16*v/(l-1);hi=h-r-16*v/(h-1)
    assert 0<lo<hi<Q(1,10000) and m0>0
    print('PASS axes, normalized to scale',D,'state squared norm',w,'E eigenvalue',mu)
    print('PASS independent R spin and K spin axes, R^2=I, JR=R, block E, dense state')
    print('r',r,'v',v,'m0',m0,'floor m0',small(m0))
    print('PASS strict gap s-f in',floor(lo*10**12),floor(hi*10**12)+1,'times 10^(-12)')
if __name__=='__main__':
    build()
    for j in [1,2,3]:
        try:build(j)
        except AssertionError:continue
        raise ArithmeticError(j)
    print('PASS rejected three changes: repeated axis, corrupted column, unnormalized phase')
