"""Exploration of spectral restrictions on transmission E and joint E,G."""
from localizer import solve
for label,pars in [
    ('e93',[.93,0,-1]),('e96',[.96,0,-1]),('e98',[.98,0,-1]),
    ('e10',[-.10,0,1]),('e25',[-.25,0,1]),('e50',[-.5,0,1]),('e70',[-.70,0,1]),
    ('eg09',[.90,-1,.5]),('eg11',[1.10,-1,-.3]),('eg14',[1.40,-1,-.7])]:
    solve(label,pars,1)

