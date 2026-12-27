"""Finite primal-dual exploration for isometries that remain isometric on
interchanging the reference and first physical qubit in the three-spin code."""
import spin_relax as s
import sys
import numpy as np
perm=np.arange(8).reshape(2,2,2).swapaxes(0,1).ravel()
J=np.eye(8)[perm]
s.kill=np.vstack([s.kill,(J@s.kill.reshape(-1,8,8)@J).reshape(-1,64)])
assert np.linalg.matrix_rank(s.kill)==6
s.raw,s.idx=s.generate();s.nv=len(s.idx)
from leak_dual import *
M0=np.kron(J,np.eye(8))
def run(omit=False):
    items=plist('free')+[('B2',z) for z in T5]
    idx=items[:-3]
    n1=1+sum(len(Z[0].T)*(len(Z[0].T)+1)//2 for _,Z in idx)
    n=n1+26
    def sl(x,eta=0.,target=1.):
        B,m=unpack(x[:n1],idx)
        w=n1;L1=0.
        for chain0 in T5:
            d=len(chain0[0].T);i,j=np.tril_indices(d);a=len(i)
            t=np.zeros((d,d));t[i,j]=t[j,i]=x[w:w+a];w+=a
            L1=L1+sum(t0@t@t0.T for t0 in chain0)
            m.append(t)
        assert w==len(x)
        pi=W.T@B['P']@W;qi=B['Q'];l=R5.T@(B['L']+L1)@R5
        y=np.kron(I,B['L'])+M0@np.kron(I,L1)@M0
        el=l.reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
        D=x[0]*sc-(np.outer(p,el)+np.outer(el,p))/2-shape(pi)-target*(G+eta/2)*f_v
        C=target*(f_r-eta*np.outer(b,b)/8)+shape(qi)
        for et in [1,-1]:
            H=W@(D-et*C@R)@W.T
            U=B['U',et]
            for sign in [-1,1]:
                for basis in high(et):
                    t=basis[0];m.append(t.T@(y+sign*U)@t)
            H+=(U@F+F@U)/2
            for d,sgn,us in raw:
                if et==sgn:
                    t=us[0];m.append(t.T@H@t)
        return m
    pr=lambda a:np.concatenate([pack(k) for k in a])
    A=np.array([-pr(sl(x,target=0)) for x in np.eye(n)]).T
    A[abs(A)<2e-11]=0.
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=5e-10;ss.max_iter=140
    cv=sp.csc_matrix((n,n));M=sp.csc_matrix(A);obj=np.eye(n)[0]
    cs=[cb.PSDTriangleConeT(len(u)) for u in sl(np.zeros(n))]
    for h in [0.,.05,.1,.15,.2]:
        prob=cb.DefaultSolver(cv,obj,M,pr(sl(np.zeros(n),h)),cs,ss)
        sol=prob.solve();x=np.array(sol.x)
        print('double',h,sol.status,sol.iterations,x[0],'gap',x[0]-S,'min',min(np.linalg.eigvalsh(t)[0] for t in sl(x,h)),'height',abs(x).max(),flush=True)
        np.savez('checks/double_slot_'+str(round(100*h))+'.npz',v=x,eta=h)
if __name__=='__main__':run()

