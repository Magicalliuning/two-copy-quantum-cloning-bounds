"""Explore ratio intervals and export the dual in the physical basis."""
import rank_refine as rr
from rank_refine import *
from pathlib import Path
import os
def loadpair():
    path=Path('cache/k2_base.npz')
    if path.exists():
        obj=object.__new__(Pair)
        with np.load(path) as z:
            obj.__dict__.update(z)
            obj.dims=list(map(int,obj.dims))
        return obj
    rr.measures=lambda M:np.zeros(0)
    obj=Pair()
    np.savez(path,base=obj.base,dims=obj.dims,q=obj.q,Y=obj.Y,meas=obj.meas)
    return obj
def readdual(z,dims):
    k=1;out=[]
    for d in dims:
        i,j=np.tril_indices(d)
        A=np.zeros((d,d))
        A[i,j]=A[j,i]=z[k:k+len(i)]/np.where(i==j,1.,np.sqrt(2))
        out.append(A);k+=len(i)
    return out,z[k:]
def lift(raw,t):
    ans=np.zeros((4,64,4,64))
    for mat,(d,j,spec) in zip(raw,outside):
        # Average over the full spin multiplet.
        for u0,u1,h,us in spec:
            for v0,v1,l,vs0 in spec:
                q=mat[u0:u1,v0:v1]
                B=sum(i@q@k.T for i,k in zip(us,vs0))/(2*j+1)
                if t==0:B=W.T@B@W
                for a in np.flatnonzero(R0[h]):
                    for c in np.flatnonzero(R0[l]):
                        ans[a,:,c,:]+=R0[h,a]*R0[l,c]*B
    return ans.reshape(256,256)
def packdual(sol,dims):
    out,y=readdual(np.array(sol.z),dims)
    A=out[len(blocks):]
    return [lift(A[:len(outside)],0),lift(A[len(outside):2*len(outside)],1)],A[-4:],y
def cover(a,l,r,top=0,goal=5.19699,level=0):
    sol=a.solve(l/1000,r/1000,top,0,verbose=False)
    if str(sol.status) in ('Solved','AlmostSolved') and sol.z[0]<goal:
        H,B,y=packdual(sol,a.dims+[8]*4)
        np.savez(f'checks/k2_{top}_{l}_{r}.npz',lift=H,small=B,scalar=y,goal=sol.z[0],primal=sol.x)
        return
    if r-l>=8 and level<8:
        t=(l+r)//2
        cover(a,l,t,top,goal,level+1);cover(a,t,r,top,goal,level+1)
    else:print('unresolved',l,r,top,flush=True)
if __name__=='__main__':
    a=loadpair()
    print('basis',a.base.shape,flush=True)
    if len(sys.argv)>1:
        goal=float(sys.argv[1])
        for left,right in zip(sys.argv[2:-1],sys.argv[3:]):
            cover(a,int(left),int(right),goal=goal)
    else:
        for l,r in [(0,240),(240,340),(340,440),(440,540),(540,640),(640,740),(740,840),(840,1000)]:
            cover(a,l,r)

