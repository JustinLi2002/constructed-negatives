"""Run after placing this directory beside the reproduced v1.9.0 temporal_models directory."""
from pathlib import Path
import json,subprocess,sys,hashlib,shutil
D=Path(__file__).resolve().parent
def go(name):
    subprocess.run([sys.executable,'-B','-X','utf8','-u',name],cwd=D,check=True)
def verify(path,expected):
    with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected
frozen=(D/'sources.json').read_bytes()
meta=json.loads(frozen)
if not (D/'sources/uniprot_sprot.fasta.gz').exists():
    try:
        go('download.py')
    finally:
        (D/'sources.json').write_bytes(frozen)
verify(D/'sources'/meta['url'].split('/')[-1],meta['sha256'])
verify(D/'sources/uniprot_sprot.fasta.gz',meta['members']['uniprot_sprot.fasta.gz'])
go('prepare.py')
go('audit_archive.py')
go('resume.py')
go('compare.py')
go('report.py')
