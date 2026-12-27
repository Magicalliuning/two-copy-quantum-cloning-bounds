"""Fit multiple frequencies for the *unconditional* physical phase bound.
Finite exchange only. The exported point still needs exact_phase.py.
"""
from phase_dual import *
from export_phase import gen
from datetime import datetime
from pathlib import Path
import sys
def fit(name,passes):
    fr={'two':[.78,1.67],'three':[.55,1.12,1.94]}[name]
    seed='checks/phase_'+name+'_0.npz'
    name+='_refined'
    dest=Path('checks/phase_'+name+'.json')
    assert not dest.exists()
    n,make,evalgrid=phase_build(fr,True)
    grid=np.linspace(0,15,15001)
    ts=np.array([0.,.24,.48,.68,.83,.955,1.06,1.21,1.42,1.64,1.92,2.30,2.62,3.0,3.8,5.4,7.5])
    if Path(seed).exists():
        with np.load(seed) as z:
            assert np.array_equal(ts,z['ts']) and np.array_equal(fr,z['freq'])
            v=evalgrid(z['x'],grid)
        minima=(v[:,1:-1]<v[:,:-2]) & (v[:,1:-1]<v[:,2:]) & (v[:,1:-1]<-3.e-7)
        ts=np.unique(np.r_[ts,grid[np.where(minima)[1]+1]])
    best=None
    for it in range(passes):
        M,dims=make(ts)
        print('begin',datetime.now().astimezone().isoformat(timespec='seconds'),name,fr,it,n,len(ts),flush=True)
        S0=cb.DefaultSettings();S0.verbose=False;S0.max_threads=1
        S0.tol_gap_abs=S0.tol_gap_rel=S0.tol_feas=8e-9;S0.max_iter=95
        A=-M[:,:n];bb=M[:,n].toarray().ravel()
        solver=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],A,bb,[cb.PSDTriangleConeT(d) for d in dims],S0)
        sol=solver.solve();x=np.array(sol.x)
        v=evalgrid(x,grid)
        minima=(v[:,1:-1]<v[:,:-2]) & (v[:,1:-1]<v[:,2:]) & (v[:,1:-1]<-3.e-7)
        nxt=np.unique(np.r_[ts,grid[np.where(minima)[1]+1]])
        print('end',datetime.now().astimezone().isoformat(timespec='seconds'),it,sol.status,sol.iterations,'target',x[0],'min sampled',v.min(),'next',len(nxt),flush=True)
        src='checks/phase_'+name+'_'+str(it)+'.npz'
        np.savez(src,x=x,ts=ts,freq=np.array(fr),coef=[1,0,0])
        if 5.19<x[0]<5.23 and (best is None or x[0]-8*v.min()<best[0]):best=(x[0]-8*v.min(),src)
        if v.min()>-9.e-7 or len(nxt)==len(ts):break
        assert len(nxt)>len(ts)
        ts=nxt
    assert best is not None
    print('export',best[1],flush=True)
    gen(best[1],'phase_'+name)
    print('FIT FINISHED',name,datetime.now().astimezone().isoformat(timespec='seconds'),flush=True)
if __name__=='__main__':fit(sys.argv[1],int(sys.argv[2]))
