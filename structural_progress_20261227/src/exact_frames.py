"""Cubic-field proof for every continuous frame/port parameter.
Exact power-basis cubic polynomials in d, converted to Bernstein form.
No floating point or optimizer, and no NumPy dependency.
"""
from fractions import Fraction as F
from math import comb
from port_certificate import lo,hi
from exact_cubic import one,zero,add,sub,total,times,mul,k,s,g4
def sign(v):
    if v==zero:return 0
    a,b,c=v
    l=a+b*(lo if b>=0 else hi)+c*(lo**2 if c>=0 else hi**2)
    h=a+b*(hi if b>=0 else lo)+c*(hi**2 if c>=0 else lo**2)
    if l>0:return 1
    if h<0:return -1
    raise ArithmeticError(v)
def K(q):return times(F(q),one)
def scale(q,a):return [times(q,v) for v in a]
def plus(*args):
    n=max(map(len,args))
    return [total(a[i] for a in args if i<len(a)) for i in range(n)]
def prod(A,B):
    out=[zero]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        for j,b in enumerate(B):out[i+j]=add(out[i+j],mul(a,b))
    return out
def bern(A,l,u):
    """Coefficients of (1+uvar)^3 A((l+u*uvar)/(1+uvar)).
    Binomially weighted Bernstein coefficients on the closed interval [l,u].
    """
    assert len(A)<=4
    out=[]
    for j in range(4):
        out.append(total(times(comb(3-i,j-b)*comb(i,b)*l**(i-b)*u**b,a)
                    for i,a in enumerate(A) for b in range(i+1) if 0<=j-b<=3-i))
    return out
g=times(F(1,4),g4);ik=times(F(1,2),s)
B2=times(F(1,4),sub(add(ik,k),K(2)))
base=[add(one,B2),times(F(1,2),sub(k,ik)),B2]
def poly(label,sgn,j,tamper=False):
    # majorize W=(sqrt(1+B^2 C)-Bd)^2 in the Bloch radius C, then
    # Young on 2 t u by t^2/5+5u^2. Optimize over T=t^2+u^2 <= (1-d^2)/2.
    if label=='pair':
        a=F(7,8);r=a
        head=[ik]
        slack=scale(F(1,25),[one,one])
    else:
        a=F(1) if sgn>0 else F(1,2)
        r=1/(1+2*a)
        head=[sub(sub(s,one),times(1+a,g))]
        slack=(scale(F(1,40),[one,K(-1)]) if sgn>0 else [K(F(1,10))])
    if tamper:slack=scale(30,slack)
    G=times((1+1/a)/2,g)
    M=sub(times(1+r,g),G)
    C=[B2,times(-F(1,2) if sgn>0 else -F(11,25),B2)]
    L=[[zero],plus([M],scale(F(6,5),C)),plus(scale(6,C),[times(-1,G)])][j]
    exceed=plus(base,[G,G],prod([one,zero,K(-1)],plus(scale(F(1,2),L),scale(-1,C))))
    return plus(head,scale(-1,exceed),scale(-1,slack))
def check(label,sgn,j,tamper=False):
    A=poly(label,sgn,j,tamper)
    z=0;pos=0
    for i in range(8):
        l=F(i,8)-(sgn<0);u=l+F(1,8)
        vals=bern(A,l,u)
        for t,v in enumerate(vals):
            expected=(label=='pair' and l==-1 and t==0) or (label=='fixed' and u==1 and t==3)
            assert sign(v)==(0 if expected else 1),(label,sgn,j,l,t,v)
            z+=int(expected);pos+=int(not expected)
    return z,pos
def checks():
    if not __debug__: raise RuntimeError('run without -O')
    assert mul(ik,k)==one and sign(B2)==1 and sign(sub(K(F(1,4)),B2))==1
    assert sign(sub(sub(one,k),times(F(11,25),add(one,k))))==1
    assert sign(sub(s,add(K(2),times(3,g))))==1
    assert sign(sub(ik,times(F(15,7),g)))==1
    # Full transport of two directions to the same frame. v_a+v_b <= 1.5
    assert sign(sub(mul(sub(s,g4),sub(s,times(2,g))),K(4)))==1
    print('PASS B<1/2, B/A>11/25; fixed and uncovered; full two-direction pairs')
    nzero=npos=0
    for label in ['pair','fixed']:
        for sgn in (-1,1):
            for j in range(3):
                z,p=check(label,sgn,j)
                print(label,'sign',sgn,'branch',j,'strict',p,'endpoint zeros',z)
                nzero+=z;npos+=p
    print('Bernstein total',npos+nzero,'strict',npos,'endpoint zeros',nzero)
    assert nzero==6 and npos==378
    for label,sgn,j in [('pair',1,1),('fixed',1,1),('fixed',-1,1)]:
        try:check(label,sgn,j,True)
        except AssertionError:print('tamper rejected',label,sgn)
        else:raise ArithmeticError
    print('PASS all continuous frame inequalities')
if __name__=='__main__':checks()
