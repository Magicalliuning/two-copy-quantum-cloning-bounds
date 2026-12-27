"""Joint spectral necessities, finite search only."""
from localizer import solve
import sys
groups=[
[(1.20,.3),(1.36,.5),(1.56,.7),(1.8,1.),(2.,1.),(2.6,2.),(3.55,3.),(5.5,5.)],
[(-.45,.3),(-.5,.5),(-.62,.5),(-.6,1.),(-.8,1.),(-.9,2.),(-1.,2.),(-1.2,3.)]]
for a,value in groups[int(sys.argv[1])]:
    s=1 if a>0 else -1
    solve('joint',[a,-s,-s*value],1)

