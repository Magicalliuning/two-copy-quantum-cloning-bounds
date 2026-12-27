"""Select and exchange contact ratios for a continuous spectral multiplier."""
from phase_dual import *
def focus(tag,freq,passes=4):
    n,make,evaluate=phase_build(freq,True)
    ts=np.array([0,.22,.4,.58,.81,1.00,1.16,1.28,1.42,1.61,1.85,2.2,2.7,3.3,4.1,5.2,7.5,10.0])
    grid=np.linspace(0,14,7001)
    print('start',tag,freq,n,flush=True)
    for it in range(passes):
        Z,dims=make(ts)
        A=-Z[:,:n];b=Z[:,n].toarray().ravel()
        cs=[cb.PSDTriangleConeT(d) for d in dims]
        ss=cb.DefaultSettings();ss.verbose=False;ss.max_threads=1;ss.tol_gap_abs=ss.tol_gap_rel=ss.tol_feas=4e-9;ss.max_iter=120
        pr=cb.DefaultSolver(sp.csc_matrix((n,n)),np.eye(n)[0],A,b,cs,ss)
        sol=pr.solve();x=np.array(sol.x)
        Y=evaluate(x,grid)
        ws=np.argmin(Y,axis=1)
        print(tag,it,sol.status,sol.iterations,'size',n,len(ts),'target',x[0],'minima',Y.min(axis=1).round(9),'at',grid[ws],flush=True)
        np.savez('checks/contact_'+tag+'.npz',ts=ts,x=x,freq=freq,mins=Y[:,::10])
        if Y.min()>-1.e-7:break
        j=np.flatnonzero(Y.min(axis=1)<-1.e-7)
        ts=np.unique(np.r_[ts,grid[ws[j]]])
    return x[0]
if __name__=='__main__':
    for arg in sys.argv[1:]:
        tag=arg.split(':')[0]
        f=[float(i) for i in tag.split('_')]
        focus(tag,f,int(arg.split(':')[1]))

