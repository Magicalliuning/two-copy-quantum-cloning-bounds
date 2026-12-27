import os,re,subprocess as sp,sys,pathlib as pl,hashlib,json
from pip._vendor.packaging.tags import sys_tags
from pip._vendor.packaging.utils import parse_wheel_filename
from pip._vendor.packaging.version import Version
from urllib.parse import urljoin,unquote
base='https://mirrors.tuna.tsinghua.edu.cn/pypi/web/simple/'
tags=list(sys_tags())
def fetch(url,fn=None):
 c=['curl','--connect-timeout','6','--max-time','35','--retry','1','-fsSL',url]
 if fn:c+=['-o',str(fn)]
 return sp.check_output(c)
art=pl.Path("cache/wheels");art.mkdir(exist_ok=True)
for pkg in sys.argv[1:]:
 for host in [base,'https://pypi.org/simple/','https://mirrors.aliyun.com/pypi/simple/']:
  try:
   page=host+pkg+'/'
   links=re.findall(r'href="([^"]+?\.whl)#sha256=([a-f0-9]{64})"',fetch(page).decode())
   sols=[]
   for u,h in links:
    filename=unquote(u.split('/')[-1])
    try:n,v,_,ts=parse_wheel_filename(filename)
    except Exception:continue
    if v.is_prerelease:continue
    good=[-tags.index(t) for t in ts if t in tags]
    if good:sols.append((v,max(good),filename,urljoin(page,u),h))
   if not sols:raise RuntimeError('no matching wheel')
   _,_,name,url,sha=max(sols)
   fn=art/name
   if not fn.exists() or hashlib.sha256(fn.read_bytes()).hexdigest()!=sha:fetch(url,fn)
   assert hashlib.sha256(fn.read_bytes()).hexdigest()==sha
   print(name,sha,flush=True)
   break
  except Exception as e:print(host,pkg,str(e)[:120],flush=True)
