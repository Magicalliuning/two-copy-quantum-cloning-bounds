"""Find a well-conditioned real Cayley chart and integer symmetric coordinates.
Floating point is used only to select the candidate and its Rayleigh vector.
Run exact_ratio.py to verify the saved data using integers and Fraction.
"""
import numpy as np
from pathlib import Path
import json
from scipy.linalg import eigh
from full_space import swap_rows,Full
from adversary import norm,qr,normalized,S
from cayley import independent
def export(src,out):
    z=np.load(src);A=qr(z['A']);X=normalized(z['X'])
    n=len(A);m=len(X);assert m==8 and n==16 and not np.iscomplexobj(A)
    rng=np.random.default_rng(33224);I=np.eye(n)
    best=-1
    for t in range(2048):
        P=I[:,rng.permutation(n)]*rng.choice([-1.,1.],n)
        v=np.linalg.svd(I+A@P.T,compute_uv=False)[-1]
        if v>best:O=P;best=v
    H=A@O.T
    K=np.linalg.solve(I+H,I-H);K=(K-K.T)/2
    print('chart gap',best,flush=True)
    d=10**7;B=np.rint(K*d).astype(np.int64)
    Y=np.rint(X*d).astype(np.int64)
    U=np.linalg.solve(I+B/d,I-B/d)@O
    f,r,v,m0,_=independent(U,normalized(Y))
    print('m=8, rational chart max delta',max(norm(A-U),norm(X-normalized(Y))),'f,r,v,m0,ratio',f,r,v,m0,(S-f)/m0,flush=True)
    assert m0>.01 and .04198<(S-f)/m0<.04199
    C=swap_rows(n)@U
    F=Full((U,C,C,U));ell=4*(n//4)**2
    Z=np.column_stack([F.lift(i,u).ravel() for i in range(4) for u in np.eye(ell)])
    val,q=eigh(Z.T@Z/4,subset_by_index=[4*ell-1,4*ell-1])
    a,col=F.metrics(normalized(Y),normalized(Y))
    p=F.power(col,explicit=True)
    print('physical',a,'W Gram',val[0],'direct',p,flush=True)
    assert abs(val[0]-p['W'])<2.e-12
    data=dict(m=m,den=d,J=B.tolist(),O=O.astype(int).tolist(),Y=Y.tolist(),
              ray=np.rint(q[:,0]*10**11).astype(np.int64).tolist(),
              lower=int(np.floor(val[0]*1e12))-2,upper=int(np.ceil(val[0]*1e12))+2)
    Path(out).write_text(json.dumps(data,separators=(',',':'))+'\n')
    np.savez('checks/ratio_float.npz',A=U,X=normalized(Y),f=f)
if __name__=='__main__':export('data/path_R08_282516.npz','checks/ratio_chart.json')

