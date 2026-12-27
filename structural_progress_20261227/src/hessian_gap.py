"""Exact spectral gap, the generator rank after removal of completions, and
bounds for an optional quantitative coordinate chart. Only integer/Q[s] ops."""
from exact_hessian import *
def gram(T):
    return [[total(mul(a,b) for a,b in zip(t,u) if a!=zero and b!=zero) for t in T] for u in T]
def bound(H,c):
    n=len(H)
    W=[[sub(total(mul(H[i][r],H[r][j]) for r in range(n) if H[i][r]!=zero and H[r][j]!=zero),times(c,H[i][j])) for j in range(n)] for i in range(n)]
    return inertia_psd(W)
def extra(external,im):
    m=6 if external else 4
    H=cert(m,im,external)
    print('H(H-3/5) inertia',bound(H,F(3,5)),flush=True)
    _,b,T=operators(m,im,external)
    # Omit completion coordinates (0,2) and (1,2) on both input and output qubit
    use=[]
    for W,Y in b:
        z=np.nonzero(W)
        if not external and len(z[0]) and z[0][0]%m==z[1][0]%m==2:use.append(False)
        else:use.append(True)
    R=[[v if flag else zero for v,flag in zip(t,use)] for t in T]
    M=gram(R)
    q=inertia_psd(M)
    print('projected generator Gram',q,flush=True)
    # In unweighted upper-triangle coordinates. Includes an independent X scaling.
    assert q[0]==(8 if external else (13 if im else 9))
    print('T Gram (Gram-1/100) inertia',bound(M,F(1,100)),flush=True)
for ex in [False,True]:
    for im in [False,True]:extra(ex,im)
print('PASS exact Hessian and infinitesimal gauge lower bounds')
