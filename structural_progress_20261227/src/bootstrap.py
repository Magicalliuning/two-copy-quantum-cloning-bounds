import urllib.request, hashlib, json, pathlib, zipfile,sys
fn=pathlib.Path("cache/pip.whl")
meta=json.load(urllib.request.urlopen("https://pypi.org/pypi/pip/json",timeout=20))
item=next(t for t in meta["urls"] if t["filename"].endswith("py3-none-any.whl"))
print(item["url"],flush=True)
urllib.request.urlretrieve(item['url'],fn)
assert hashlib.sha256(fn.read_bytes()).hexdigest()==item['digests']['sha256']
with zipfile.ZipFile(fn) as z: z.extractall('deps')
print('pip',meta['info']['version'])
