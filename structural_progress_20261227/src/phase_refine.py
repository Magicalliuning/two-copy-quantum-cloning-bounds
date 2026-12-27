"""Resume from a finite phase program by adding all current unfavorable ratios."""
from phase_dual import *
def phase_refine(source,tag,passes,pen=0.,slope=0.,uf=1.):
    z=np.load(source);ts=z['ts'];freq=list(z['freq']);x=z['x']
    # Optional support plane f*uf + slope*v + pen*m0
    func=phase_build
    if pen or slope or uf!=1.:
        import phase_dual as ph
        oldV,oldR=ph.f_v.copy(),ph.f_r.copy()
        ph.f_v=oldV*(uf+(slope+2*pen)/(4*G))
        ph.f_r=uf*oldR-pen*np.outer(b,b)/8
    n,make,evaluate=func(freq,True)
    if pen or slope or uf!=1.:
        ph.f_v=oldV;ph.f_r=oldR
        ts=np.array([0,.3,.55,.85,1.1,1.4,1.75,2.1,2.5,3.1,3.8,4.5,6,8])
    grid=np.linspace(0,20,20001)
    def add(ts,x):
        y=evaluate(x,grid)
        ii=(y[:,1:-1]<y[:,:-2])&(y[:,1:-1]<y[:,2:])&(y[:,1:-1]<-3.e-7)
        v=np.where(ii)[1]+1
        return np.unique(np.r_[ts,grid[v]]),np.round(y.min(axis=1),9)
    if not pen and not slope and uf==1.:
        ts,old=add(ts,x);print('seed',old,flush=True)
    for it in range(passes):
        Z,dims=make(ts)
        M=-Z[:,:n];bb=Z[:,n].toarray().ravel()
        cs=[cb.PSDTriangleConeT(d) for d in dims]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=7e-9;ss.max_iter=100
        pr=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],M,bb,cs,ss)
        sol=pr.solve();x=np.array(sol.x)
        nxt,err=add(ts,x)
        print('refine',tag,it,sol.status,sol.iterations,'n',len(ts),'target',x[0],'grid',err,'next',len(nxt),flush=True)
        np.savez('checks/opt_'+tag+'_'+str(it)+'.npz',ts=ts,x=x,freq=freq,coef=[uf,slope,pen])
        if np.min(err)>-2e-6 or len(nxt)==len(ts):break
        ts=nxt
if __name__=='__main__':phase_refine(sys.argv[1],sys.argv[2],int(sys.argv[3]),*map(float,sys.argv[4:]))

