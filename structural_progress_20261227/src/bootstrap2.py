from pathlib import Path
import subprocess as sp, json, hashlib, zipfile, re, os, sys
def fetch(url):
    return sp.check_output(['curl','--retry','3','--connect-timeout','8','--max-time','40','-fsSL',url])
pkg="pip"
links=fetch("https://mirrors.tuna.tsinghua.edu.cn/pypi/web/simple/pip/").decode()
paths=re.findall(r'href="([^"]+?pip-[^/"]+?py3-none-any.whl)#sha256=([a-f0-9]{64})"',links)
from urllib.parse import urljoin
p=next((p for p in reversed(paths) if "pip-25.3-" in p[0]),paths[-1])
print(p,flush=True)
fn=Path("cache/pip.whl")
fn.write_bytes(fetch(urljoin('https://mirrors.tuna.tsinghua.edu.cn/pypi/web/simple/pip/',p[0])))
assert hashlib.sha256(fn.read_bytes()).hexdigest()==p[1]
with zipfile.ZipFile(fn) as z:z.extractall('deps')
