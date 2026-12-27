"""Physical Hilbert-Schmidt costs for spectral changes of R and G.
Exploration only. Use independent verifier on the entire real line."""
from phase_dual import *
from export_phase import gen
from pathlib import Path
import json
q=p-(V[0,0]+V[1,1])/2
def make_D(name):
    if name=='R':return V.reshape(4,-1).T@V.reshape(4,-1)
    if name=='G':return np.outer(q,q)
    if name=='spin':return V.reshape(4,-1).T@V.reshape(4,-1)-2*np.outer(p-q,p-q)
    if name=='C':return np.eye(64)
    raise ValueError(name)
def solve(label,kind,factor,passes=1,save=False):
    D=make_D(kind)*factor
    n,make,ev=phase_build([1.],True,dispersion=D)
    ts=np.array([0,.32,.6,.79,.96,1.14,1.34,1.6,1.95,2.5,3.6,5.3]) if passes==1 else np.array([0.,.18,.35,.55,.74,.88,.96,1.2,1.5,1.85,2.25,2.75,3.3,4.,5.5,7.])
    grid=np.linspace(0,14,14001)
    for it in range(passes):
        Z,dims=make(ts)
        cs=[cb.PSDTriangleConeT(d) for d in dims]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=1e-8;ss.max_iter=120
        pr=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],-Z[:,:n],Z[:,n].toarray().ravel(),cs,ss)
        sol=pr.solve();x=np.array(sol.x)
        v=ev(x,grid)
        idx=(v[:,1:-1]<v[:,:-2])&(v[:,1:-1]<v[:,2:])&(v[:,1:-1]<-4.e-7)
        nxt=np.unique(np.r_[ts,grid[np.where(idx)[1]+1]])
        print(kind,'factor',factor,'pass',it,sol.status,'value',x[0],'required squared',(S-x[0])/factor,'min',v.min(),'rows',len(ts),'->',len(nxt),flush=True)
        if v.min()>-1.8e-6 or len(nxt)==len(ts):break
        ts=nxt
    if save:
        name='comm_'+label
        path='checks/'+name+'.npz'
        np.savez(path,x=x,ts=ts,freq=[1.])
        gen(path,name)
        pth=Path('checks/'+name+'.json')
        z=json.loads(pth.read_text())
        z['kind']=kind;z['more']=[int(round(10**6*factor))]
        pth.write_text(json.dumps(z,separators=(',',':'))+'\n')
if __name__=='__main__':
    if sys.argv[1]=='trial':
        for k,l in [('G',1.),('G',10.),('R',.1),('R',.25),('R',1.),('spin',.5),('C',.05),('C',.2)]:
            solve('temp',k,l)
    else:solve(sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]),True)

