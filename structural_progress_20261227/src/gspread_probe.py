"""Upper dispersion planes for G. Preliminary sampling only."""
from moment_phase import solve,S
for c,j in [(.4,.15),(.45,.3),(.5,.5),(.55,.3),(.6,.16)]:
    r=solve('gmax',-2*c*j,j,passes=1,save=False)
    print('gmax',c,j,'variance ceiling',(r-S)/j+c*c,flush=True)
