#!/usr/bin/env python3
import csv, hashlib, os, re, shutil, sys, zipfile
from pathlib import Path
kit, repo, ssd = map(Path,sys.argv[1:4]); download=Path.home()/'Downloads'
archive=ssd/'CrossSpecies_MASH_Mphi/Checkpoints/20261202_mphi_classification'
snap=repo/'checkpoints/20261202_mphi_classification'
if snap.exists() or archive.exists(): raise SystemExit('STOP: checkpoint target already exists; inspect it before retrying.')
archive.mkdir(parents=True); shutil.copytree(kit/'archive',archive/'current_thread'); shutil.copytree(kit/'snapshot',snap)
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
 return h.hexdigest()
expected={r['file']:r['role'] for r in csv.DictReader((snap/'expected_other_thread.tsv').open(),delimiter='\t')}
pat=re.compile(r'(?:Human.*(?:MASH|Mphi)|Mouse.*(?:MASH|Mphi)|Human_Mouse_Mphi).*v1\.0\.(?:6[1-9]|7[01])(?:p\d+)?(?!\d)',re.I)
extra=re.compile(r'Human_Mouse_Mphi_(?:ExpandedMarkerAudit|MarkerOptimization)_v1\.0\.[123](?!\d)|Human_MASH_Axis1_5State_ClassificationMarker_DotPlot|Mouse_MASH_v1\.0\.58_DotPlots',re.I)
allowed={'.r','.py','.sh','.md','.tsv','.xlsx','.pdf','.png','.svg','.zip','.txt','.csv','.log'}; scripts={'.r','.py','.sh'}
rows=[]; seen=set(); located=set(); captured=set()
def keep_code(p, h):
 if h in captured:return
 o=snap/'local_code'/h[:12]/p.name; o.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(p,o); captured.add(h)
def inspect_zip(p,h):
 try:
  with zipfile.ZipFile(p) as z:
   for item in z.infolist():
    member=Path(item.filename)
    if item.is_dir() or member.is_absolute() or '..' in member.parts or member.suffix.lower() not in scripts or item.file_size>5_000_000:continue
    b=z.read(item); dh=hashlib.sha256(b).hexdigest()
    if dh in captured:continue
    o=snap/'local_code'/dh[:12]/member.name; o.parent.mkdir(parents=True,exist_ok=True); o.write_bytes(b); captured.add(dh)
    rows.append([p.name+'::'+item.filename,'ZIP_MEMBER',str(p),str(o.relative_to(repo)),len(b),dh])
 except (OSError,zipfile.BadZipFile,RuntimeError) as e: print('WARNING: cannot inspect ZIP',p,e)
for label,root in [('DOWNLOADS',download),('SSD',ssd),('REPO',repo)]:
 for dp,dirs,names in os.walk(root):
  d=Path(dp); dirs[:]=[n for n in dirs if n not in {'.git','renv','.Rproj.user','node_modules','__pycache__'} and not (d/n).is_symlink() and (d/n)!=archive and (d/n)!=snap and (d/n)!=kit]
  for name in names:
   p=d/name
   if p.suffix.lower() not in allowed or p.is_symlink():continue
   rel=str(p.relative_to(root)); target=name in expected or pat.search(rel) or extra.search(rel)
   if not target:continue
   try:
    h=digest(p); n=p.stat().st_size
   except OSError as e: print('WARNING:',p,e); continue
   located.add(name); dest=''
   if label=='DOWNLOADS':
    o=archive/'other_local_files'/h[:12]/name; o.parent.mkdir(parents=True,exist_ok=True)
    if not o.exists():shutil.copy2(p,o)
    dest=str(o)
   elif label=='SSD':dest=str(p)
   if p.suffix.lower() in scripts: keep_code(p,h)
   if p.suffix.lower()=='.zip' and h not in seen: inspect_zip(p,h)
   seen.add(h); rows.append([name,label,str(p),dest,n,h])
with (snap/'local_file_inventory.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['name','source','original_path','archive_or_code_path','bytes','sha256']);w.writerows(sorted(rows))
with (snap/'expected_file_status.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['name','role','status']);w.writerows((n,r,'FOUND' if n in located else 'MISSING') for n,r in expected.items())
print('Local file records:',len(rows),'Expected located:',len(located&set(expected)),'/',len(expected));print('Missing expected:');print('\n'.join(n for n in expected if n not in located));print('SSD archive:',archive);print('Git snapshot:',snap)
