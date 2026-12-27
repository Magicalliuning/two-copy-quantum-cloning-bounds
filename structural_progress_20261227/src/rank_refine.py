"""Physical rank-two program with one-column supports and interval cuts."""
from rank_pair import *
from scipy.optimize import brentq
def support(l):
    g=G/(1-l); assert 0<g<np.sqrt(2)
    a=brentq(lambda t:4*(t-1)**2*(4*t*t-g*g)-g*g*(2*t-1),1,2)
    return 2*l+2*(1-l)*(g+a+g*g/16*(1/(a-1)+3/a))
lams=[-2,-1,-.5,-.2,0,.1,.2,.24,.28,.32]
def measures(M):
    ss=[]
    # Hermitian contraction against any residual direction.
    for a in [np.array([1,0,0,0]),np.array([0,0,0,1])]+[
      np.array([1,t*z,t*z.conjugate(),t*t]) for z in [1,1j] for t in [.5,1,2]]:
        H=np.einsum('ij,ijkl->kl',np.outer(a.conj(),a).real,M)
        y=p@H@p;r=sum(u@H@u for u in V.reshape(4,64));v=p@H@b/4
        ss.extend([(support(l)-2*l)*y-(1-l)*r-4*G*v for l in lams])
    return np.array(ss)
class Pair:
    def __init__(self,extra=None):
        n=len(vs);mm=[];meta=[];meas=[];more=[];Y=[]
        for y in np.eye(n):
            m,M0=expandpair(y);constraints(M0,m)
            meta.append(par(M0));meas.append(measures(M0))
            if extra:more.append(extra(M0))
            Y.append(np.array([[(p@M0[j,t]).reshape(8,8) for j in (0,3)] for t in (0,3)]))
            mm.append(np.concatenate([-pack(z) for z in m]))
        self.base=np.array(mm).T;self.dims=[len(z) for z in m]
        self.q=np.array(meta).T;self.Y=np.array(Y);self.meas=np.array(meas).T
        self.extra=np.array(more).T if extra else None
    def build(self,left,right,top=2,mode=2):
        z=self.q;u,v,w,r0,r1,v0,v1,c,y0,y1,f=z
        ss=[(left+right)*w-v-left*right*u]
        if top:ss.extend([y0+c-S*u,y1+c-S*v])
        if top>1:ss.extend([2*u-r0-c/right,2*v-r1-left*c])
        if mode:ss.extend(self.meas[:(2*len(lams) if mode==1 else None)])
        if mode>2 and self.extra is not None:ss.extend(self.extra)
        aa=[self.base]
        for t in [0,1]:
            D0,D1=self.Y[:,t,0],self.Y[:,t,1]
            for h in [D1-left*D0,right*D0-D1]:aa.append(np.array([-pack(m) for m in h]).T)
        aa.append(-np.array(ss))
        return np.vstack(aa),self.dims+[8]*4,len(ss)
    def solve(self,left,right,top=2,mode=2,save=False,verbose=False):
        A,dims,npos=self.build(left,right,top,mode)
        u,v,w,r0,r1,v0,v1,c,y0,y1,f=self.q
        A=np.vstack([u+v,A])
        bb=np.zeros(len(A));bb[0]=1
        cs=[cb.ZeroConeT(1)]+[cb.PSDTriangleConeT(d) for d in dims]+[cb.NonnegativeConeT(npos)]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1e-9;ss.max_iter=150
        A[abs(A)<1e-11]=0.
        prob=cb.DefaultSolver(sp.csc_matrix((len(vs),len(vs))),-f,sp.csc_matrix(A),bb,cs,ss)
        sol=prob.solve();x=np.array(sol.x);z=np.array(sol.z)
        q=self.q@x
        print('k2',left,right,top,mode,str(sol.status),sol.iterations,'objective',round(-sol.obj_val,10),'dual',round(sol.z[0],10),'ratio',round(np.sqrt(abs(q[1]/q[0])),6),'cuts',[(i,round(h,4)) for i,h in enumerate(z[-npos:]) if h>1e-4][:16],flush=True)
        if verbose and np.isfinite(sol.obj_val):
            print('r,e,v,e',q[3]/q[0],q[4]/q[1],q[5]/q[0],q[6]/q[1],'q',q)
        if save:np.savez(f'checks/refine_{left}_{right}_{top}_{mode}.npz',x=x,dual=z)
        return sol
if __name__=='__main__':
    a=Pair()
    for mode in (0,1,2):
        for l,r in [(0.24,1.),(.24,.45),(.35,.36),(.5,.51),(.67,.68),(.8,.81),(.95,1.)]:
            a.solve(l,r,2,mode,verbose=True)

