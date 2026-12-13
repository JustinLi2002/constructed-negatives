"""Fetch only the pinned public portable DIAMOND release and frozen ESM2 checkpoint."""
from pathlib import Path
import hashlib, zipfile, requests, json
out=Path(__file__).resolve().parent/'resources'
out.mkdir(exist_ok=True)
esm='https://huggingface.co/facebook/esm2_t12_35M_UR50D/resolve/6fbf070e65b0b7291e7bbcd451118c216cff79d8/'
manifest={}
for name,url,size,digest in [
 ('diamond-windows.zip','https://github.com/bbuchfink/diamond/releases/download/v2.2.9/diamond-windows.zip',3476864,'72c38e1bf0e0822389f72192ec284479ea8df92ad89435b38a38a04e412006b3'),
 ('config.json',esm+'config.json',778,None),
 ('vocab.txt',esm+'vocab.txt',93,None),
 ('model.safetensors',esm+'model.safetensors',136008798,'e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0')]:
 p=out/name
 if not p.exists():
  with requests.get(url,stream=True,timeout=(15,80)) as r:
   r.raise_for_status()
   with (out/(name+'.part')).open('wb') as o:
    for buf in r.iter_content(2**20): o.write(buf)
  p=out/(name+'.part')
 with p.open('rb') as f: h=hashlib.file_digest(f,'sha256').hexdigest()
 assert p.stat().st_size==size and (not digest or digest==h),(p,h)
 if p.name!=name:p.rename(out/name)
 manifest[name]=dict(source=url,bytes=size,sha256=h)
 print(name,h,flush=True)
 if name.endswith('.zip'):
  with zipfile.ZipFile(out/name) as z:
   member,=[a for a in z.namelist() if Path(a).name.lower()=='diamond.exe']
   (out/'diamond.exe').write_bytes(z.read(member))
(out/'sources.json').write_text(json.dumps(manifest,indent=2))
