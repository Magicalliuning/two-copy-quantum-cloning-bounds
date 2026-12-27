"""Restricted physical product cone for a projective K* K on the active span.
Every C_a^* C_b obeys nine annihilating vector relations. Exploratory."""
import spin_relax as s
import numpy as np
import sys
def split_annihilator():
    P=s.b.reshape(8,8)/2
    assert np.linalg.norm(P@P-P)<1.e-13
    L=np.stack([(L@Z.reshape(8,8)@R).ravel() for Z in s.kill for L in [P,np.eye(8)-P] for R in [P,np.eye(8)-P]])
    assert np.linalg.matrix_rank(L)==9
    return L
s.kill=split_annihilator()
s.raw,s.idx=s.generate();s.nv=len(s.idx)
from spin_relax import *
from export_planes import plane
def tracecone(eta=0.):
    M=[];L=[];f=[]
    for e in np.eye(nv):
        t,v,g=program(e)
        _,H,Q=expand(e)
        M.append(t);L.append(v)
        f.append(g+eta*(p@H@b/2-b@Q@b/8))
    A=np.array([np.concatenate(([L[i]],*[-pack(z) for z in M[i]])) for i in range(nv)]).T
    bb=np.zeros(len(A));bb[0]=1
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(U)) for U in M[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1e-10;ss.max_iter=200
    prob=cb.DefaultSolver(sp.csc_matrix((nv,nv)),-np.array(f),sp.csc_matrix(A),bb,cs,ss)
    sol=prob.solve();x=np.array(sol.x)
    _,H,Q=expand(x)
    print('tracecone',eta,sol.status,sol.iterations,sol.z[0],'gap',sol.z[0]-S,'m0',p@H@b/2-b@Q@b/8,'v',p@H@b/4,flush=True)
    name='projected_'+str(round(eta*1000))
    np.savez('checks/plane_'+name+'.npz',primal=x,dual=sol.z,pars=[1.,0.,eta],H=H,Q=Q)
    plane(name)
def main():
    print('projected dimension',nv,'annihilators',np.linalg.matrix_rank(kill),flush=True)
    for z in sys.argv[1:]:
        if z=='trace':
            for c in [0.,.04,.1,.3,.5]:tracecone(c)
        elif z=='free':
            import leak_dual as le
            pr=le.probdata('free',1.)
            for c in [0.,.04,.1,.3]:
                pr('projected_free_'+str(round(c*1000)),em=c)
        elif z=='phase':
            from phase_focus import focus
            focus('projected',[1.],1)
        else:raise ValueError(z)
if __name__=='__main__':main()

