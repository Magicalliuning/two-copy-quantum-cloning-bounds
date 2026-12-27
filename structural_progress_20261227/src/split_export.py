"""Project the fitted point to exact affine constraints with a sparse rational
system in the cubic field. The checker reads only the exported integer tables."""
from split_fit import *
from sympy.polys.matrices import DomainMatrix
from math import lcm
import json
# Coordinates in Q[s], columns map [1,s,s²] to k [1,s,s²].
kt=np.array([[17,2,0],[2,0,2],[-1,0,0]],dtype=np.int64)
def data(A,e,x,rounding):
    mat=A[:,0,:-4]+u*A[:,1,:-4]
    mat/=np.maximum(np.linalg.norm(mat,axis=1),1.e-9)[:,None]
    z=np.linalg.norm(mat,axis=0)
    M0=mat/np.maximum(z,1.e-8)[None,:]
    Q,R,j=la.qr(M0.T,pivoting=True,mode='economic')
    rk=sum(abs(np.diag(R))>1.e-8)
    H=M0[j[:rk]]
    _,hh,v=la.qr(H,pivoting=True,mode='economic')
    assert abs(np.diag(hh)).min()>1e-8
    print('solve',rk,'dim',3*rk,'condition',np.linalg.cond(H[:,v[:rk]]),'point',float(e),flush=True)
    I=A[j[:rk]]
    p0=v[:rk];p1=v[rk:]
    den=lcm(rounding,e.denominator)
    # Use rational values on nonpivots, all three field coefficients on pivots.
    pnum=np.array([int(round(x[i]*rounding))*(den//rounding) for i in p1],dtype=object)
    A0,A1=[q[:,:-4] for q in (I[:,0],I[:,1])]
    W=den*np.array([[1,0,0],[0,1,0],[0,0,1],[0,0,0]],dtype=object)
    W[3,0]=e.numerator*(den//e.denominator)
    C=I[:,0,-4:].astype(object)@W+I[:,1,-4:].astype(object)@W@kt.T
    C[:,0]+=A0[:,p1].astype(object)@pnum
    C+=(A1[:,p1].astype(object)@pnum)[:,None]*kt[:,0]
    A2=np.kron(A0[:,p0],np.eye(3,dtype=int))+np.kron(A1[:,p0],kt)
    R=DomainMatrix.from_list_sympy(len(A2),len(A2),A2.tolist()).to_sparse()
    b=DomainMatrix.from_list_sympy(len(A2),1,(-C.reshape(-1,1)).tolist()).to_sparse()
    sol,d=R.solve_den(b,method='rref')
    t=np.array([int(z) for z in sol.to_Matrix()],dtype=object).reshape(-1,3)
    d=int(d);assert d
    assert not np.any(A2.astype(object)@t.ravel()+d*C.ravel())
    X=np.zeros((len(x),3),dtype=object)
    X[p0]=t;X[p1,0]=pnum*d
    expr=np.concatenate((X,W*d),axis=0)
    N=den*d
    if N<0:expr=-expr;N=-N
    assert not np.any(A[:,0].astype(object)@expr+A[:,1].astype(object)@expr@kt.T)
    U=expr[:-4]
    xp=np.array(U,dtype=float)@np.array([1,S,S*S])/float(N)
    print('exact all-sample contact equations pass, denominator bits',N.bit_length(),'reconstruction error',np.linalg.norm(xp-x),flush=True)
    return U,N
def main(tag):
    e=Fraction('/'.join(tag.split('_')[-2:]))
    V=read();d=np.load('tmp/split_fit_'+tag+'.npz')
    U,N=data(d['eq'],e,d['x'],10**13)
    out={'den':N,'eta':[e.numerator,e.denominator]}
    for key,W in zip(keys,V):
        Y=W.reshape(len(W),-1)
        # Use only nonzeros, rather than multiplying dense Python integer arrays.
        A=np.zeros((3,Y.shape[1]),dtype=object)
        for v,r in zip(U,Y):
            idx=np.flatnonzero(r)
            A[:,idx]+=v[:,None]*r[idx].astype(object)
        out[key]=A.reshape((3,)+W.shape[1:]).tolist()
    file=Path('checks/split_'+tag+'.json')
    file.write_text(json.dumps(out,separators=(',',':'))+'\n')
    print('wrote',file,'bytes',file.stat().st_size,flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:main(tag)

