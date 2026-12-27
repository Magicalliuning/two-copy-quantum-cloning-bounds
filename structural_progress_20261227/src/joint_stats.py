import sys,json,glob,math,numpy as np
from collections import Counter
S=5.197042499290087486
for name in sys.argv[1:]:
    rows=[json.loads(s) for s in open(name) if s.strip()]
    f=np.array([r['f'] for r in rows]);r=np.array([r['r'] for r in rows]);v=np.array([r['v'] for r in rows])
    mask=f>S-1e-9
    print(name,len(rows),mask.sum(),'v_range_boundary',np.round([v[mask].min(),v[mask].max()],9) if mask.any() else 'NA','other',Counter([round(x,5) for x in f[~mask]]).most_common(3), 'tails', ((f-S)>1e-10).sum())
