"""Resume only uncompleted stages; run one workload at a time to reduce memory pressure."""
from run import *
import shutil
for arm in ('full_sp','paired_sp','paired_am'):
    for entry in (D/arm/'logs').glob('*.log'):
        if not entry.with_suffix('.ok').exists() and not entry.with_suffix('.first').exists():
            shutil.copyfile(entry,entry.with_suffix('.first'))
step('full_sp','seq.py embed')
for arm in ('full_sp','paired_sp','paired_am'):analysis(arm)
log('DONE')
