"""Append-only task packs: atomic indexed commits, bounded files, ZIP records.

One persistent .pack/.json/.lock triplet per task. A ZIP record contains one
completed truth/fit directory. The pack is fsynced BEFORE the index is atomically
replaced and its directory fsynced. Bytes beyond the committed index are ignored
and truncated under lock on resume. Readers use immutable index snapshots.
"""
import argparse,contextlib,fcntl,hashlib,io,json,os,shutil,sys,tempfile,uuid,zipfile
from pathlib import Path,PurePosixPath
from common import work,task_spec,config,panels,hlabel,methods_for,read,sha,verify,lock,atomic_json


def fit_key(h,panel,method):return f'fits/{hlabel(h)}/{panel}/{method}'


def expected_keys():
    return {'truth'}|{fit_key(h,p,m) for h in config()['simulation']['h2'] for p in panels() for m in methods_for(p)}


def safe_member(name):
    p=PurePosixPath(name)
    return bool(name) and not p.is_absolute() and '..' not in p.parts and '\\' not in name


def durable_json(path,obj):
    temp=path.with_suffix(path.suffix+'.partial')
    with temp.open('w') as f:
        json.dump(obj,f,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno())
    os.replace(temp,path)
    fd=os.open(path.parent,os.O_RDONLY)
    try:os.fsync(fd)
    finally:os.close(fd)


class TaskArchive:
    def __init__(self,task):
        self.task=int(task);self.identity=task_spec(self.task)
        self.root=work()/'archives';self.stem=self.root/f'task_{self.task:04d}'
        self.pack=self.stem.with_suffix('.pack');self.index_path=self.stem.with_suffix('.json');self.lock_path=self.stem.with_suffix('.lock')
        self.binding=sha(work()/'specification.json')
        self.refresh()

    def refresh(self):
        self.index=read(self.index_path) if self.index_path.exists() else {'schema':'append_pack_v1','identity':self.identity,'binding':self.binding,'committed_bytes':0,'records':{},'complete':False}
        if self.index['schema']!='append_pack_v1' or self.index['identity']!=self.identity or self.index['binding']!=self.binding:raise RuntimeError('Archive identity/specification mismatch')
        cursor=0
        for record in self.index['records'].values():
            if record['offset']<0 or record['length']<=0 or record['offset']+record['length']>self.index['committed_bytes']:raise RuntimeError('Invalid record bounds')
            cursor=max(cursor,record['offset']+record['length'])
        if cursor!=self.index['committed_bytes']:raise RuntimeError('Invalid committed archive length')
        if self.pack.exists():
            if self.pack.stat().st_size<cursor:raise RuntimeError('Truncated committed task pack')
        elif cursor:raise RuntimeError('Missing committed task pack')
        return self.index

    @contextlib.contextmanager
    def writer(self):
        self.root.mkdir(parents=True,exist_ok=True)
        with lock(self.lock_path):
            token=uuid.uuid4().hex
            with self.pack.open('a+b') as f:
                fcntl.flock(f,fcntl.LOCK_EX);self.refresh();f.truncate(self.index['committed_bytes']);f.flush();os.fsync(f.fileno())
                self.index_path.with_suffix('.json.partial').unlink(missing_ok=True)
                # Updating the lease while holding the pack lock prevents an old
                # orphaned child from appending after a replacement writer starts.
                with self.lock_path.open('w') as lease:
                    json.dump({'token':token,'pid':os.getpid()},lease);lease.flush();os.fsync(lease.fileno())
            previous={k:os.environ.get(k) for k in ['RCC_ARCHIVE_LEASE','RCC_ARCHIVE_TASK']}
            os.environ.update(RCC_ARCHIVE_LEASE=token,RCC_ARCHIVE_TASK=str(self.task))
            try:yield self
            finally:
                for k,v in previous.items():
                    if v is None:os.environ.pop(k,None)
                    else:os.environ[k]=v

    def _check_lease(self):
        lease=read(self.lock_path)
        if not os.environ.get('RCC_ARCHIVE_LEASE') or lease['token']!=os.environ['RCC_ARCHIVE_LEASE'] or os.environ.get('RCC_ARCHIVE_TASK')!=str(self.task):raise RuntimeError('Missing/stale archive writer lease')

    def has(self,key):return key in self.index['records']

    def finished(self):return expected_keys()<=self.index['records'].keys()

    def put(self,key,folder,metadata=None,require_complete=True):
        folder=Path(folder)
        if require_complete and not verify(folder):raise RuntimeError('Cannot archive an incomplete directory')
        buffer=io.BytesIO()
        with zipfile.ZipFile(buffer,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
            for p in sorted(folder.rglob('*')):
                if p.is_symlink():raise RuntimeError('Symlink in checkpoint directory')
                if p.is_file():z.write(p,p.relative_to(folder).as_posix())
        payload=buffer.getvalue();digest=hashlib.sha256(payload).hexdigest()
        # One writer per task; pack lock also serializes helper subprocesses.
        with self.pack.open('a+b') as f:
            fcntl.flock(f,fcntl.LOCK_EX);self._check_lease();self.refresh()
            if key in self.index['records']:return False # terminal outcomes immutable
            f.truncate(self.index['committed_bytes']);f.seek(0,os.SEEK_END);offset=f.tell();f.write(payload);f.flush();os.fsync(f.fileno())
            updated=json.loads(json.dumps(self.index));updated['records'][key]={'offset':offset,'length':len(payload),'sha256':digest,'metadata':metadata or {}}
            updated['committed_bytes']=offset+len(payload);updated['complete']=expected_keys()<=updated['records'].keys()
            durable_json(self.index_path,updated);self.index=updated
        return True

    @contextlib.contextmanager
    def report_record(self,key):
        """Seek within one committed ZIP; validate small report inputs only.

        Full-posterior integrity remains available through audit(). Reading summaries
        does not scan or decompress result.rds/posterior.npz for every fit.
        """
        r=self.index['records'][key]
        class Window(io.RawIOBase):
            def __init__(self,f):self.f=f;self.pos=0
            def readable(self):return True
            def seekable(self):return True
            def tell(self):return self.pos
            def seek(self,offset,whence=0):
                target=offset if whence==0 else self.pos+offset if whence==1 else r['length']+offset
                if target<0 or target>r['length']:raise ValueError('Seek outside committed record')
                self.pos=target;return target
            def read(self,size=-1):
                n=r['length']-self.pos if size<0 else min(size,r['length']-self.pos)
                self.f.seek(r['offset']+self.pos);b=self.f.read(n);self.pos+=len(b);return b
        with self.pack.open('rb') as f,zipfile.ZipFile(Window(f)) as z:
            if not all(safe_member(n) for n in z.namelist()):raise RuntimeError('Unsafe archive member')
            root=zipfile.Path(z)
            manifest=read(root/'complete.json')
            # All fields consumed by report.py/figures.py; large posteriors are excluded.
            for name,digest in manifest['files'].items():
                if name.endswith(('.json','.tsv')):
                    if sha(root/name)!=digest:raise RuntimeError('Report-input checksum failed: '+name)
            yield root

    @contextlib.contextmanager
    def record(self,key,hashes=True):
        r=self.index['records'][key]
        with self.pack.open('rb') as f:f.seek(r['offset']);payload=f.read(r['length'])
        if len(payload)!=r['length'] or (hashes and hashlib.sha256(payload).hexdigest()!=r['sha256']):raise RuntimeError('Task-pack record checksum failed: '+key)
        with zipfile.ZipFile(io.BytesIO(payload)) as z:
            if not all(safe_member(n) for n in z.namelist()):raise RuntimeError('Unsafe archive member')
            yield zipfile.Path(z)

    def restore(self,key,destination):
        destination=Path(destination);destination.mkdir(parents=True,exist_ok=True)
        with self.record(key) as root:
            z=root.root
            for info in z.infolist():
                if info.is_dir():continue
                out=destination/info.filename;out.parent.mkdir(parents=True,exist_ok=True)
                with z.open(info) as a,out.open('wb') as b:shutil.copyfileobj(a,b)
        if (key=='truth' or key.startswith('fits/')) and not verify(destination):raise RuntimeError('Restored checkpoint is incomplete')
        return destination

    def audit(self):
        for key in self.index['records']:
            with self.record(key) as root:
                if key=='truth' or key.startswith('fits/'):
                    if not verify(root):raise RuntimeError('Archived checkpoint lacks completion marker')
        return len(self.index['records'])


@contextlib.contextmanager
def node_scratch(task):
    # Never fall back to the experiment/project results directory.
    candidate=os.environ.get('RCC_NODE_SCRATCH') or os.environ.get('SLURM_TMPDIR') or ('/tmp' if sys.platform.startswith('linux') else tempfile.gettempdir())
    base=Path(candidate).resolve();base.mkdir(parents=True,exist_ok=True)
    from common import BASE
    if base==BASE or BASE in base.parents or base in BASE.parents or base==work() or work() in base.parents:raise RuntimeError('Scratch must be outside the shared bundle/results; set RCC_NODE_SCRATCH to node-local storage')
    old=os.environ.get('RCC_TASK_SCRATCH')
    with tempfile.TemporaryDirectory(prefix=f'ancestry_task{task}_',dir=base) as d:
        os.environ['RCC_TASK_SCRATCH']=d
        try:yield Path(d)
        finally:
            if old is None:os.environ.pop('RCC_TASK_SCRATCH',None)
            else:os.environ['RCC_TASK_SCRATCH']=old


def checkpoint_job(job,method):
    archive=TaskArchive(job['identifiers']['task']);folder=Path(job['output'])/method
    # Keep native diagnostics/logs inside the record, not as extra shared files.
    for filename in ['r_worker.log','rsparsepro_worker.log','job.json']:
        p=Path(job['output'])/filename
        if p.exists():shutil.copy2(p,folder/('_'+filename))
    from evaluation import evaluate_saved,read_table
    from fit import load_ld
    import numpy as np
    truth=read_table(Path(job['truth']))
    full_truth=read_table(Path(job['truth_full']))
    row,pip,details=evaluate_saved(folder,truth,load_ld(job['ld'],job['p']),full_truth)
    calibration=[]
    if row['scored']:
        causal=set(full_truth.loc[full_truth.causal==1,'variant_index'])
        for i in range(10):
            mask=(pip>=i/10)&((pip<(i+1)/10) if i<9 else (pip<=1))
            calibration.append({'bin_lower':i/10,'n_snps':int(mask.sum()),
                'sum_pip':float(pip[mask].sum()),
                'n_causal':len(set(truth.study_variant_index.to_numpy()[mask])&causal)})
    def finite_json(x):
        if isinstance(x,dict):return {k:finite_json(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [finite_json(v) for v in x]
        if isinstance(x,np.generic):x=x.item()
        if isinstance(x,float) and not np.isfinite(x):return None
        return x
    atomic_json(folder/'evaluation.json',finite_json({'schema':'ld_free_v2_study_indexed',
        'row':row,'credible_sets':details,'calibration':calibration}))
    manifest=read(folder/'complete.json')
    manifest['files']['evaluation.json']=sha(folder/'evaluation.json')
    atomic_json(folder/'complete.json',manifest)
    summary=read(folder/'summary.json')
    fields=['status','method','h2','panel','region','draw','L_true','sequence_length','length_mb',
            'locus_replicate','elapsed_seconds','reported_convergence','convergence_basis',
            'convergence_tol','max_iter','timing_scope','total_rsparsepro_iterations','n_training_attempts','niter','reached_iteration_cap','selected_rss_converged',
            'selected_parameter_converged','selected_rss_converged_upstream','selected_rss_convergence_reason','piw_selection','all_candidates_converged','n_rss_nonconverged_candidates',
            'n_parameter_nonconverged_candidates','fallback_single_effect','iw_relative_elbo_change',
            'rss_fitted','qc_n_removed','qc_causal_removed','qc_elapsed_seconds','rss_elapsed_seconds','slalom_eligible','slalom_suspicious','p','p_study','lambda','lambda_hat','lambda_used','lambda_estimation_seconds','selected_initialization','n_initializations','n_converged_initializations','total_iw_iterations','elbo_final']
    archive.put(fit_key(job['identifiers']['h2'],job['identifiers']['panel'],method),folder,{k:summary.get(k) for k in fields})


def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='action',required=True)
    a=sub.add_parser('checkpoint');a.add_argument('--job',type=Path,required=True);a.add_argument('--method',required=True)
    a=sub.add_parser('inspect');a.add_argument('--task',type=int,required=True);a.add_argument('--verify',action='store_true')
    a=sub.add_parser('extract');a.add_argument('--task',type=int,required=True);a.add_argument('--key',required=True);a.add_argument('--output',type=Path,required=True)
    x=p.parse_args()
    if x.action=='checkpoint':checkpoint_job(read(x.job),x.method)
    else:
        archive=TaskArchive(x.task)
        if x.action=='extract':archive.restore(x.key,x.output);print('Extracted',x.key,'to',x.output)
        else:
            if x.verify:archive.audit()
            print(json.dumps(archive.index,indent=2))

if __name__=='__main__':main()
