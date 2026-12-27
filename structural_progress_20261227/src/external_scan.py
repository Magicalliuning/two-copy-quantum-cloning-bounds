import numpy as np
from hessian_scan import ops
from adversary import cubic
A,X=cubic(6);X/=X[0,0]
for ic in [0,1]:
    H,bas=ops(6,A,X,ic)
    print('m6',ic,'nullity',sum(np.linalg.eigvalsh(H)<1e-9),flush=True)
    old=[0,1,3,4];act=[0,1,4];ext=[2,5]
    for case in [0,1,2]:
        ix=[]
        for i,(W,Y) in enumerate(bas):
            if np.any(W):
                a,b=[z[0]%6 for z in np.nonzero(W)]
                if a in act and b in ext or b in act and a in ext:ix.append(i)
            elif case>0:
                a,b=[z[0] for z in np.nonzero(Y)]
                if a in (old if case==2 else act) and b in ext or b in (old if case==2 else act) and a in ext:ix.append(i)
        c=H[np.ix_(ix,ix)]
        nc=np.setdiff1d(np.arange(len(bas)),ix)
        print('ext',ic,case,'dim',len(c),'cross',np.linalg.norm(H[np.ix_(ix,nc)]),'evals',np.round(np.linalg.eigvalsh(c),9),flush=True)
