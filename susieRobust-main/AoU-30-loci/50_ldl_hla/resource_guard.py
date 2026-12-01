"""Read-only Linux/cgroup resource checks; never resize an app or start services."""
import json
import shutil
from pathlib import Path
GIB = 1024**3

def memory_snapshot(proc=Path('/proc'), cgroup=Path('/sys/fs/cgroup')):
    info={}
    for line in (proc/'meminfo').read_text().splitlines():
        fields=line.split()
        if len(fields)>=2:info[fields[0].rstrip(':')]=int(fields[1])*1024
    total=info['MemTotal']; available=info.get('MemAvailable',info.get('MemFree',0))
    # Include this process's nested cgroup and ancestors, not just the host root.
    directories={cgroup, cgroup/'memory'}
    membership=proc/'self/cgroup'
    if membership.exists():
        for line in membership.read_text().splitlines():
            _,controllers,relative=line.split(':',2)
            if controllers=='' or 'memory' in controllers.split(','):
                base=cgroup if controllers=='' else cgroup/'memory'
                folder=base/relative.lstrip('/')
                if '..' in Path(relative).parts:continue
                directories.add(folder)
                directories.update(p for p in folder.parents if p==base or base in p.parents)
    limits=[]
    for directory in directories:
        for lname,uname in [('memory.max','memory.current'),('memory.limit_in_bytes','memory.usage_in_bytes')]:
            lp=directory/lname;up=directory/uname
            if not lp.is_file() or not up.is_file():continue
            value=lp.read_text().strip()
            if value=='max':continue
            limit=int(value);used=int(up.read_text())
            if limit>0:
                total=min(total,limit);available=min(available,max(0,limit-used));limits.append(limit)
    return dict(effective_total_gib=total/GIB,available_gib=available/GIB,
                container_limits_gib=[v/GIB for v in sorted(set(limits))])

def check_resources(directory,verbose=False):
    try:status=memory_snapshot()
    except (OSError,KeyError,ValueError) as error:
        raise RuntimeError('Cannot verify Linux app memory; run this bundle inside the AoU Hail/Spark app') from error
    status['free_disk_gib']=shutil.disk_usage(directory).free/GIB
    if verbose:print('HLA resource check: '+json.dumps(status),flush=True)
    if status['effective_total_gib']<56:
        raise RuntimeError('HLA requires a 64-GB-class app (at least 56 GiB visible to this process). Do not run on the previous 16-GB app. No resources have been changed.')
    if status['available_gib']<40:
        raise RuntimeError('HLA needs at least 40 GiB available before starting a worker. Close other analyses or use a larger app, then resume.')
    if status['free_disk_gib']<25:
        raise RuntimeError('HLA needs at least 25 GiB free disk space at each worker boundary; free space before resuming.')
    return status

if __name__=='__main__':check_resources(Path(__file__).resolve().parent,verbose=True)
