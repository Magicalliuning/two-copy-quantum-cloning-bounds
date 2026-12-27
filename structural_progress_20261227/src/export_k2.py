"""Round the rank-two duals in the original 16x16 Choi coordinates.
No reduced-spin table is needed by the independent integer checker.
"""
from pathlib import Path
import numpy as np
import json,sys,itertools
unit=10**12
def rotate3(M):
    # The small multipliers from unrestricted 8x8 cones need projection
    # onto the physical three-spin commutant before reusing them globally.
    U=np.eye(8).reshape(2,2,2,8)
    C=np.array([U.transpose(*perm,3).ravel() for perm in itertools.permutations(range(3))])
    return (C.T@np.linalg.lstsq(C.T,M.ravel(),rcond=1.e-10)[0]).reshape(8,8)
def roundmat(M):
    n=M.shape[0]
    A=np.rint((M+M.T)*(.5*unit)).astype(np.int64)
    A+=1000*np.eye(n,dtype=np.int64)
    return A
def sparse(A):
    i,j=np.where(np.triu(A)!=0)
    return np.stack([i,j,A[i,j]],axis=1).tolist()
def one(filename,obj=None):
    z=np.load(filename)
    _,key,left,right=Path(filename).stem.split('_')
    assert key=='0'
    A=[roundmat(q) for q in z['lift']]
    B=[roundmat(rotate3(q)) for q in z['small']]
    assert z['scalar'].shape==(1,)
    c=int(round(z['scalar'][0]*unit));assert c>=0
    target=int(np.ceil(float(z['goal'])*10**7+1))*10**5 if obj is None else obj
    print(filename,'target',target/unit,'min dual eigenvalue',min(np.linalg.eigvalsh(q)[0] for q in A+B)/unit,'interval coefficient',c/unit,flush=True)
    return dict(left=int(left),right=int(right),target=target,H=[sparse(a) for a in A],B=[sparse(a) for a in B],scalar=c)
def export(name,files):
    vals=sorted([one(q) for q in files],key=lambda v:v['left'])
    Path('checks/'+name+'.json').write_text(json.dumps(dict(unit=unit,certs=vals),separators=(',',':'))+'\n')
if __name__=='__main__':
    export(sys.argv[1],sys.argv[2:])

