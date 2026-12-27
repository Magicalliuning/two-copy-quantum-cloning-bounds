"""Explore support for the one-singlet upper check. Strict point checks only."""
import sys
from singlet_asym import *
def run():
    width=int(sys.argv[1]);end=int(sys.argv[2]);extra=float(sys.argv[3])
    for l in range(0,end,width):
        r=l+width
        mu=r/1000
        z=solve(1-l/1000,mu,strict=1e-6,extra=-2*extra)
        print('interval',l,r,'target',z+2*extra,'gap',5.197042499290087-z-2*extra,flush=True)
if __name__=='__main__':run()

