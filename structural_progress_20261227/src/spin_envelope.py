"""Locate support planes of the physical three-coordinate projection.
No certification by numerical optimization; use the separate rational check."""
import spin_relax as t
from spin_relax import np,cb,sp,G,S,pack
def run():
    vv=[];mm=None
    for y in np.eye(t.nv):
        mm0,H,Q=t.expand(y)
        C=t.W@t.shape(H)@t.W.T;D=t.shape(Q)
        for U in t.test:mm0.extend([U.T@C@U,U.T@D@U])
        f,r,v,n=t.phys(H,Q)
        m0=2*(v-t.b@Q@t.b/16)
        vv.append([f,r,v,m0,n])
        if mm is None:mm=[]
        mm.append(mm0)
    f,r,v,m0,nn=np.array(vv).T
    A=np.array([np.concatenate(([nn[i]],*[-pack(z) for z in mm[i]])) for i in range(t.nv)]).T
    bb=np.zeros(len(A));bb[0]=1
    cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(len(U)) for U in mm[0]]
    ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=2e-10;ss.max_iter=200
    def plane(a,b,c,label=None):
        obj=a*f+b*v+c*m0
        prob=cb.DefaultSolver(sp.csc_matrix((t.nv,t.nv)),-obj,sp.csc_matrix(A),bb,cs,ss)
        sol=prob.solve();x=np.array(sol.x)
        p=np.array(vv).T@x
        print('plane',a,b,c,'max',round(obj@x,12),'f,r,v,m0',np.round(p[:4],9),'status',sol.status,flush=True)
        if label:np.savez('checks/plane_'+label+'.npz',dual=sol.z,x=x,pars=[a,b,c])
    plane(1,0,0)
    for a,o,name in [(1,v,'vhi'),(-1,v,'vlo'),(1,m0,'mhi'),(-1,m0,'mlo')]:
        # optimize a*o given f>=s
        A1=np.vstack([A[:1],-f,A[1:]]);b1=np.r_[1,-S,bb[1:]]
        cs1=[cs[0],cb.NonnegativeConeT(1)]+cs[1:]
        sol=cb.DefaultSolver(sp.csc_matrix((t.nv,t.nv)),-a*o,sp.csc_matrix(A1),b1,cs1,ss).solve()
        x=np.array(sol.x);print('condition',name,'Lagrange',sol.z[1],'f,r,v,m0',np.round(np.array(vv).T@x,10),sol.status,flush=True)
        h=round(sol.z[1],3)
        if h>0 and h<1000:plane(h,a if o is v else 0,a if o is m0 else 0,name)
    for b in [.02,.05,.1,.2,.5,1.,2.,5.,10.,20.,50.]:
        plane(1,0,-b)
if __name__=='__main__':run()
