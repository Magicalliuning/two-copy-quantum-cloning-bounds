"""Continuous-family dual in Jordan coordinates for block diagonal R."""
import numpy as np
import scipy.sparse as sparse
import clarabel as cb
import sys
S=5.197042499290087486;G=4/(S-1)
def op(t):
    u=np.sqrt(1-t*t)
    a=np.array([[t,u],[u,-t]])
    return np.array([a,np.diag([1,-1])@a@np.diag([1,-1])])
def mat(x):
    a,b,c=x
    return np.array([[a,c],[c,b]])
def Mi(m):
    return np.array([m,m*np.array([[1,-1],[-1,1]])])
def constr(x,ts,trace=False):
    I=np.eye(2)
    R=[];U=[];V=[];Z=[];Y=[];cons=[]
    for t,v in zip(ts,x[:-1].reshape(-1,9)):
        r=op(t);R.append(r)
        v0=Mi(mat(v[:3]));u0=4*I-v0-2*v0[::-1];U.append(u0);V.append(v0)
        z=Mi(mat(v[3:6])); y=Mi(mat(v[6:9])); Z.append(z);Y.append(y)
        cons.extend([np.block([[u0[0],I],[I,z[0]]]),np.block([[v0[0],I],[I,y[0]]])])
    for a in range(len(ts)):
        for b in range(a+1):
            h=np.zeros((4,4))
            for j in (0,1):
                h+=np.kron(R[a][j],R[b][j])
                h+=G/2*(np.kron(I-R[a][j],Z[b][j])+np.kron(I+R[a][j],Y[b][j])+np.kron(Z[a][j],I-R[b][j])+np.kron(Y[a][j],I+R[b][j]))
            for ii in [[0,3],[1,2]]:
                cons.append(I*x[-1]-h[np.ix_(ii,ii)])
                if trace and np.linalg.eigvalsh(cons[-1])[0]<1e-6:
                    print('active',ts[a],ts[b],ii,np.linalg.eigvalsh(cons[-1]),'vec',np.linalg.eigh(cons[-1])[1][:,0])
    return cons
def pack(M):
    n=len(M);i,j=np.tril_indices(n)
    return M[i,j]*np.where(i==j,1.,np.sqrt(2))
def sdp(fun,n,c,verbose=False):
    m=fun(np.zeros(n))
    cs=[cb.PSDTriangleConeT(len(M)) for M in m]
    ss=cb.DefaultSettings();ss.verbose=verbose;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-10
    ss.max_iter=200
    b=np.concatenate([pack(M) for M in m])
    A=sparse.csc_matrix(np.array([b-np.concatenate([pack(M) for M in fun(d)]) for d in np.eye(n)]).T)
    prob=cb.DefaultSolver(sparse.csc_matrix((n,n)),c,A,b,cs,ss)
    sol=prob.solve();print(sol.status,sol.obj_val,sol.iterations,flush=True)
    return np.array(sol.x)
def main(N):
    ts=np.linspace(0.,1.,N)
    n=len(ts)*9+1
    x=sdp(lambda z:constr(z,ts),n,np.eye(n)[-1])
    np.set_printoptions(precision=8,suppress=True,linewidth=160)
    print('sdp minus s',x[-1]-S,'V',x[:-1].reshape(-1,9)[:,:3],flush=True)
    constr(x,ts,True)
    np.savez('data/dual'+str(N)+'.npz',x=x,ts=ts)
if __name__=='__main__':main(int(sys.argv[1]))
