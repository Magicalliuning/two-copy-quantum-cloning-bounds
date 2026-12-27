"""Diagnostic slopes for a non-scalar transmission effect on active columns."""
from moment_phase import solve,S
if __name__=='__main__':
    for c,t in [(.92,1),(.93,3),(.93,8),(.94,18),(.89,3),(.95,3)]:
        a=solve('emv',0,0,passes=1,save=False,mv=2*t*c,ee=-t)
        print('center',c,'coef',t,'target',a-t*c*c,'required H square',(S-a)/t+c*c,flush=True)
