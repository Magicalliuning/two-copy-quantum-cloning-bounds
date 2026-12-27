"""Kernel ranks for the antisymmetric multiplicity subspace.
For h=2 the repeated-label matrix is [[0,1],[-1,0]]. For larger h, each
independent antisymmetric basis matrix gives the same quadratic form.
"""
from exact_collision import *
if not __debug__: raise RuntimeError('run without -O')
def directions(im):
    for n in [8,3]:
        for a in range(n):
            for b in range(a+int(im or n==3),n):
                X=zeros(n,n);X[a,b]=1
                if b!=a:X[b,a]=-1 if im or n==3 else 1
                T=zmat(kron(X,Sk),im)
                if n==8:yield T,zmat(zeros(6,6))
                else:yield zmat(zeros(16,16)),T
def sec(z):
    # Since the baseline does not vary, t² here is the actual path parameter.
    return fourth('',z)
def ranks(im):
    bases=list(directions(im));n=len(bases)
    diag=[sec(x) for x in bases];A=[[zero]*(n+1) for _ in range(n+1)]
    for i in range(n):
        A[i][i]=times(2,diag[i])
        for j in range(i):
            A[i][j]=A[j][i]=sub(sub(sec(plus(bases[i],bases[j])),diag[i]),diag[j])
        if i%10==0:print('skew label, imaginary',im,'row',i,flush=True)
    rank,z=eliminate(A)
    print('imaginary',im,'size',n,'rank',rank,'nullity',n-rank,flush=True)
    assert z==zero and (n,rank)==((31,26) if im else (39,28))
if __name__=='__main__':
    print('backend',dt,flush=True)
    ranks(False);ranks(True)
    print('PASS skew multiplicity block has exactly 11+5 gauge null directions')

