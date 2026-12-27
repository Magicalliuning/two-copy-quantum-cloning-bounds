"""Explore signed centered G and E,G constraints with real and complex inputs."""
from moment_phase import solve,S
if __name__=='__main__':
    for i,j in [(1.765,2.103),(1,1.2),(1.5,1.8),(2.,2.4),(2.3,2.8),(.7,.86)]:
        x=solve('cov',-i,0,j,passes=1,save=False,mv=-j/2)
        print('cov',i,j,'adjusted',x+i/2,'gap',x+i/2-S,flush=True)
