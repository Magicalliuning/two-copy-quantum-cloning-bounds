"""Dyadic subdivision; for k2gap only intervals from 240 through 1000 needed."""
from rank_gap import *
def dyadic(a,d,l,r,t,goal,step=0):
    val=worker(a,d,l,r,t,save=True)
    if 4.9<val<goal:return [(l,r)]
    if (r-l)<7 or step>6:
        print('REFINE',l,r,t,flush=True);return []
    m=(l+r)//2
    return dyadic(a,d,l,m,t,goal,step+1)+dyadic(a,d,m,r,t,goal,step+1)
if __name__=='__main__':
    a=loadpair();d=crossterm()
    t=float(sys.argv[1])
    out=[]
    for l,r in zip([240,320,400,480,600,800],[320,400,480,600,800,1000]):
        out+=dyadic(a,d,l,r,t,5.19696)
    print('list',' '.join(f'checks/k2gap_0_{l}_{r}.npz' for l,r in out),flush=True)

