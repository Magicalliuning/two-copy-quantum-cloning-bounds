"""Read the slot's symmetric gates and report matched physical recomputations."""
import json,numpy as np,glob
from pathlib import Path
from full_space import read,solve_sym,S,G,W,swap_rows
from scipy.linalg import eigvalsh
def files():
    return {v['file']:v for p in sorted(glob.glob('logs/full*.jsonl')) for v in map(json.loads,open(p))}
def chosen():
    return [f for f in files() if any(t in f for t in ['base_cont_','/joint_','/dense_','/compress_','/family_']) or ('/cayley_' in f and not ('_positive' in f or '_ratio' in f))]
def get(f):
    U,X,Y,_=read(f)
    A=U[0];B=swap_rows(len(A))@A
    assert np.array_equal(U[0],U[-1]) and np.array_equal(U[1],B) and np.array_equal(U[2],B)
    return A,X
def survey(f):
    A,X=get(f);m=len(X);n=m*2
    B=A@(np.eye(n)*1.5-.5*(A.conj().T@A))
    K=(B[:m,:m]+B[m:,m:])/2;E=K.conj().T@K
    R=(B.conj().T@swap_rows(n)@B).reshape(2,m,2,m).transpose(0,2,1,3).reshape(4,m,m)
    T=sum(np.kron(u,u.conj().T) for u in R)
    V=2*G*(np.kron(E,np.eye(m))+np.kron(np.eye(m),E))
    vals=[]
    for sig in [1,-1]:
        i,j=np.triu_indices(m,int(sig==-1))
        key=i*m+j;flip=j*m+i
        w=np.where(i==j,2**-.5,1.)
        for parity in [1,-1]:
            H=V+parity*T
            Z=H[np.ix_(key,key)]+sig*H[np.ix_(key,flip)]
            H=Z*w[None,:]*w[:,None]
            vals.extend((eigvalsh(H,subset_by_index=[max(0,len(H)-2),len(H)-1])-S).tolist()[::-1])
    return vals
if __name__=='__main__':
    rows=[]
    for f in chosen():
        e=survey(f)
        print(f,' '.join('%.4g'%y for y in e),flush=True)
        rows.append(e)
    print('COUNT',len(rows),'maxima',np.max(rows,axis=0),flush=True)

