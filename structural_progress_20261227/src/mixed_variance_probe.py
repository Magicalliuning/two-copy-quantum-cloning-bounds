"""Diagnostics for H-centered distance from E to a multiple of G."""
from moment_phase import solve,S
import sys
if __name__=='__main__':
    for b in map(float,sys.argv[1:]):
        a=.92-.42*b
        t=2.5/(1+4*b*b)
        val=solve('probe',-2*t*a*b,-t*b*b,2*t*b,passes=1,save=False,mv=2*t*a,ee=-t)
        print('mixed slope',b,'center',a,'penalty',t,'target',val-t*a*a,'required square',(S-val)/t+a*a,flush=True)
