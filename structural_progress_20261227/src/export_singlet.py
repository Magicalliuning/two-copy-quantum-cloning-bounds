"""Freeze positive physical multipliers for the singular branch.
Only JSON is required by the independent standard-library verifier."""
import json,contextlib,io
from pathlib import Path
from singlet_asym import *
D0=10**11
def freeze(l,r):
    x=solve(1-l/1000,r/1000,strict=2.e-6,extra=-.08,tag=True)
    assert x[0]+.08<5.195
    a=x[4:];B,Z,*_=basis()
    out=[]
    for n in [6,3,6,3,9]:
        m=n*(n+1)//2
        A=np.einsum('i,ijk->jk',a[:m],make_basis(n))
        out.append(np.rint(A*D0).astype('int64').tolist())
        a=a[m:]
    assert not len(a)
    return dict(l=l,r=r,positive=np.rint(x[1:4]*D0).astype('int64').tolist(),M=out)
if __name__=='__main__':
    nodes=[0,20,35,45,55,65,70,75,80,85]
    data=dict(den=D0,intervals=[freeze(l,r) for l,r in zip(nodes,nodes[1:])])
    Path('checks/singlet.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('EXPORTED',len(nodes)-1,flush=True)

