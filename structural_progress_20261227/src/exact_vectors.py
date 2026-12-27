"""Independent comparison with two native one-step power kernels.
Python standard library only. No floating-point parsing, arithmetic or BLAS.
Every input and output is a C hexadecimal literal. The reference forms the
two full Bell columns, applies each adjoint, and encloses the cubic weight
and the normalization via rational intervals. The native kernels use doubles.
"""
from fractions import Fraction as F
from math import isqrt,lcm
from pathlib import Path
from itertools import product
import sys
if not __debug__:raise RuntimeError('run without -O')
D=10**65
def poly(s):return s**3-2*s*s*D-17*s*D*D+2*D**3
a,b=5*D,6*D
while b-a>1:
    k=(a+b)//2
    if poly(k)>0:b=k
    else:a=k
assert poly(a)<0<poly(b)
g0=4*D*D//(b-D);g1=-((-4*D*D)//(a-D))
def number(u):
    if u[0]=='-':return -number(u[1:])
    s,e=u.split('p');assert s.startswith('0x')
    x,_,y=s[2:].partition('.')
    return int(x+y,16)*F(2)**(int(e)-4*len(y))
def vals(line):return [number(u) for u in line.split()]
def integers(x,d):
    y=[v*d for v in x]
    assert all(v.denominator==1 for v in y)
    return [v.numerator for v in y]
def gate(line,n):
    z=integers(vals(line),16);assert len(z)==2*n*n
    A=[[(i,z[2*(i*n+j)],z[2*(i*n+j)+1]) for i in range(n) if z[2*(i*n+j)] or z[2*(i*n+j)+1]] for j in range(n)]
    for j,h in product(range(n),repeat=2):
        x=y=0
        for i,u,v in A[j]:
            r,s=z[2*(i*n+h):2*(i*n+h+1)]
            x+=u*r+v*s;y+=u*s-v*r
        assert (x,y)==(256*(j==h),0)
    return A
def swap(A):
    p=len(A)//4
    return [[(2*p*((i//p)%2)+p*(i//(2*p))+i%p,u,v) for i,u,v in c] for c in A]
def columns(A,B,reverse):
    m,n=len(A)//2,len(B)//2
    L=[]
    for i,j in product(range(m),range(n)):
        v=[]
        for b,d in product(range(2),repeat=2):
            z=(2*d+b if reverse else 2*b+d)
            for u,x,y in A[i+b*m]:
                for h,r,s in B[j+d*n]:v.append(((z*2*m+u)*2*n+h,x*r-y*s,x*s+y*r))
        L.append(v)
    return L
def forward(L,X,N):
    R=[0]*(2*N)
    for k,col in enumerate(L):
        a,b=X[2*k:2*k+2]
        for i,x,y in col:
            R[2*i]+=a*x-b*y;R[2*i+1]+=a*y+b*x
    return R
def back(L,R):
    X=[]
    for col in L:
        a=b=0
        for i,x,y in col:
            u=R[2*i];v=R[2*i+1]
            a+=u*x+v*y;b+=v*x-u*y
        X.extend((a,b))
    return X
def endpoints(h,p,q):
    # Sum the two endpoint lifts of their adjoints. No normalization here.
    out=[0]*len(h)
    for i,j,k,l in product(range(4),range(p),range(q),range(2)):
        e=[2*((z*4*p+z*p+j)*4*q+i*q+k)+l for z in range(4)]
        f=[2*((z*4*p+i*p+j)*4*q+z*q+k)+l for z in range(4)]
        a=sum(h[v] for v in e);b=sum(h[v] for v in f)
        for v in e:out[v]+=a
        for v in f:out[v]+=b
    return out
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def error(v,L,R):return max(abs(v-L),abs(v-R))
def compare(A,B,C,K,X,Y,out,results,den,perm=False):
    p,q=len(A)//4,len(C)//4;N=64*p*q
    u=columns(A,C,False);w=columns(B,K,True)
    h=forward(u,X,N);k=forward(w,Y,N)
    xx=X+Y;nn=dot(xx,xx);scale=2*den**4
    assert dot(h,h)+dot(k,k)==4*den**4*nn
    off=back(u,k)+back(w,h)
    diag=back(u,endpoints(h,p,q))+back(w,endpoints(k,p,q))
    if perm:
        m=2*p
        for t in [off,diag]:
            assert t[:len(X)]==t[len(X):]
            for i,j in product(range(m),repeat=2):
                assert t[2*(i*m+j)]==t[2*(j*m+i)] and t[2*(i*m+j)+1]==0
    R=2*dot(xx,off);V=dot(xx,diag);assert V>=0
    L=F(R*D+g0*V,scale*D*nn);U=F(R*D+g1*V,scale*D*nn)
    assert L<=U and U-L<F(1,10**60)
    e0=error(results[0],L,U);e1=error(results[1],L,U)
    # Unnormalized shifted step times 2*den^4*D, then normalize the pair to sqrt(2).
    box=[]
    for z,i,j in zip(xx,off,diag):
        m=(2*i+3*scale*z)*D
        l,u=sorted((m+g0*j,m+g1*j));box.append((l,u))
    nlo=sum(min(l*l,r*r) if l*r>0 else 0 for l,r in box)
    nhi=sum(max(l*l,r*r) for l,r in box)
    assert nlo>0
    lo=isqrt(2*nlo);hi=isqrt(2*nhi)+1
    assert len(out)==len(box)
    ec=F(0)
    for v,(x,y) in zip(out,box):
        a,b=F(2*x,hi if x>=0 else lo),F(2*y,lo if y>=0 else hi)
        assert a<=b and b-a<F(1,10**59)
        ec=max(ec,error(v,a,b))
    return e0,e1,ec,N
def run(path,neg):
    t=iter(Path(path).read_text().splitlines())
    maxv=[F(0)]*3;cases=count=fails=0
    for hdr in t:
        typ,a,b=hdr.split();a=int(a);b=int(b)
        if typ=='G':
            A,B,C,K=[gate(next(t),n) for n in [4*a,4*a,4*b,4*b]]
            den=16
            X,Y=[integers(vals(next(t)),1) for i in range(2)]
            results=vals(next(t))
            out=vals(next(t))+vals(next(t))
        else:
            assert typ=='P'
            p=list(map(int,next(t).split()))
            assert sorted(abs(i) for i in p)==list(range(1,2*a+1))
            if b==0:assert min(p)>0
            A=K=[[(abs(i)-1,1 if i>0 else -1,0)] for i in p]
            B=C=swap(A);den=1
            x=vals(next(t))
            X=Y=integers(x,lcm(*(u.denominator for u in x)))
            results=vals(next(t));results[0]/=dot(x,x)
            out=vals(next(t))*2
        assert len(X)==len(Y)==len(out)//2==len(A)*len(C)//2
        e0,e1,ec,N=compare(A,B,C,K,X,Y,out,results,den,typ=='P')
        assert e0<F(1,10**12)
        if ec>F(1,10**10) or e1>F(1,10**10):fails+=1
        if not neg:assert max(e1,ec)<F(1,10**12)
        maxv=[max(u,v) for u,v in zip(maxv,[e0,e1,ec])]
        cases+=1;count+=len(out)//(2 if typ=='P' else 1)
        print('case',typ,a,b,'physical N',N,'ceil err x1e16',[-((-u*10**16).__floor__()) for u in (e0,e1,ec)],flush=True)
    assert cases==(6 if typ=='G' else 22)
    if neg:assert fails>=cases-1
    else:assert not fails
    print('PASS',path,'negative' if neg else 'positive','cases',cases,'scalar coordinates',count,'rejected',fails,
          'ceil(max errors * 10^16)',[-((-u*10**16).__floor__()) for u in maxv],flush=True)
if __name__=='__main__':run(sys.argv[1],len(sys.argv)>2 and sys.argv[2]=='negative')

