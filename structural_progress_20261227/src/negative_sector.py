"""Independent tracial bound on the minus branch of the symmetric Bell columns."""
from spin_relax import *
from export_planes import plane
def generate():
    mm=[];L=[];f=[]
    for e in np.eye(nv):
        m,H,Q=expand(e)
        C=W@shape(H)@W.T;D=shape(Q)
        for U in test:m.extend([U.T@C@U,U.T@D@U])
        _,r,v,t=phys(H,Q)
        mm.append(m);L.append(t);f.append(4*G*v-r)
    A=np.array([np.concatenate(([L[i]],*[-pack(z) for z in mm[i]])) for i in range(nv)]).T
    bb=np.zeros(len(A));bb[0]=1
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(U)) for U in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-10;ss.max_iter=200
    prob=cb.DefaultSolver(sp.csc_matrix((nv,nv)),-np.array(f),sp.csc_matrix(A),bb,cs,ss)
    sol=prob.solve()
    print('negative branch',sol.status,sol.iterations,sol.obj_val,sol.z[0],flush=True)
    np.savez('checks/plane_minus.npz',dual=sol.z,pars=[-1.,8*G,0.])
    plane('minus')
if __name__=='__main__':generate()

