"""Candidate upper matrix for the absolute value of the saved integral Y."""
import json
from pathlib import Path
import numpy as np
z=json.loads(Path('checks/ratio_chart.json').read_text())
Y=np.array(z['Y'],float)
D,U=np.linalg.eigh(Y)
B=(U*abs(D))@U.T
print('Y spectrum',D,'absolute eig residual',np.linalg.norm(B@B-Y@Y))
q=10**6;P=np.rint(((B+B.T)/2+.2*np.eye(len(Y)))*q).astype(np.int64)
print('candidate margin in squares',np.linalg.eigvalsh((P/q)@(P/q)-Y@Y)[0])
Path('checks/ratio_abs.json').write_text(json.dumps({'q':q,'P':P.tolist()},separators=(',',':'))+'\n')

