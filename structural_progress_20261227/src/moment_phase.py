"""Bounds for scalar moments of the negative compression in physical coordinates.
Exploration only. Continuous inequalities require a separate integer checker."""
import phase_dual as ph
from phase_dual import *
from export_phase import gen
from pathlib import Path
import json,sys
q=(2*p-V[0,0]-V[1,1])/2
def row(a,b):
    return (np.outer(a,b)+np.outer(b,a))/2
def basis():
    # t=Tr G x²; y=Tr G x G x; b is 4K*K; e=Tr E x G x.
    return row(p,q),row(q,q),row(b,q)/4
def pack(a,y,e):
    return sum(z*M for z,M in zip((a,y,e),basis()))
def solve(tag,a,y,e=0.,passes=3,save=True,uf=1.,mv=0.,ee=0.):
    old=ph.f_v.copy(),ph.f_r.copy()
    more=pack(a,y,e)
    ph.f_v=old[0]*(uf+mv/(4*G))+(more+ee*row(b,b)/16)/G
    ph.f_r=old[1]*uf
    n,make,evaluate=phase_build([1.],True)
    ph.f_v,ph.f_r=old
    ts=np.array([0.,.22,.46,.70,.86,.96,1.1,1.25,1.5,1.8,2.1,2.6,3.2,4.,5.5,7.])
    if passes==1:ts=np.array([0.,.32,.6,.79,.96,1.14,1.34,1.6,1.95,2.5,3.6,5.3])
    grid=np.linspace(0,13,13001)
    for it in range(passes):
        Z,dims=make(ts);A=-Z[:,:n];bb=Z[:,n].toarray().ravel()
        cs=[cb.PSDTriangleConeT(d) for d in dims]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=8e-9;ss.max_iter=95
        pr=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],A,bb,cs,ss)
        sol=pr.solve();x=np.array(sol.x)
        v=evaluate(x,grid)
        ii=(v[:,1:-1]<v[:,:-2])&(v[:,1:-1]<v[:,2:])&(v[:,1:-1]<-3.e-7)
        next0=np.unique(np.r_[ts,grid[np.where(ii)[1]+1]])
        print(tag,'a,y,e,uf,mv,ee',a,y,e,uf,mv,ee,'step',it,sol.status,'target',x[0],'diff',x[0]-uf*S,'min',v.min(),'pts',len(ts),'->',len(next0),flush=True)
        if v.min()>-7e-7 or len(next0)==len(ts):break
        ts=next0
    if save:
        src='checks/moment_'+tag+'.npz'
        np.savez(src,x=x,freq=np.array([1.]),ts=ts,coef=[uf,mv,0.],more=[a,y,e,ee])
        gen(src,'moment_'+tag)
        fn=Path('checks/moment_'+tag+'.json')
        w=json.loads(fn.read_text());w['more']=[int(round(t*1e6)) for t in [a,y,e,ee]]
        fn.write_text(json.dumps(w,separators=(',',':'))+'\n')
    return x[0]
if __name__=='__main__':
    if sys.argv[1]=='trial':
        for tag,a,y in [('t1',.15,0),('t2',-.18,0),('v1',.5,-.45),('v2',.8,-.7),('v3',1.1,-1.),('v4',1.6,-1.4)]:
            solve(tag,a,y,passes=1,save=False)
    else:
        tag=sys.argv[1];passes=int(sys.argv[2])
        vals=list(map(float,sys.argv[3:]));a,y,e,uf,mv,ee=(vals+[0.,0.,0.,1.,0.,0.][len(vals):])
        solve(tag,a,y,e,passes,True,uf,mv,ee)

