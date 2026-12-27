"""Exploration only, outer planes in (t,v) for a uniform mixed dispersion test."""
from moment_phase import solve,S
for b,c in [(0.25,1.),(.25,-.75),(.25,.6),(.25,-.4),(.15,.9),(.15,-.8),(.4,.6),(.4,-.5)]:
    y=solve('line',b*c,0,passes=1,save=False,mv=c)
    print('line',b,c,'limit',(y-S)/c,flush=True)
