"""Export immutable report snapshots, never posterior packs or LD matrices."""
import argparse,json,zipfile,io,hashlib
from pathlib import Path
from common import BASE,read

def main():
 p=argparse.ArgumentParser();p.add_argument('--allow-provisional',action='store_true');p.add_argument('--output',type=Path,default=BASE/'s21_v9_gaussian_results.zip');a=p.parse_args()
 c=read(BASE/'config.json');payloads=[];completion={}
 for exp in c['experiments']:
  source=BASE/'results'/(c['run_id']+'_'+exp)/'report.zip'
  if not source.exists():raise SystemExit(f'Missing {source}; run report.py first')
  content=source.read_bytes()
  with zipfile.ZipFile(io.BytesIO(content)) as z:
   done=json.loads(z.read('report/completion.json'));completion[exp]=done
   if not a.allow_provisional and not (done['complete'] and done['all_fits_valid']):
    raise SystemExit(f'{exp} incomplete or has terminal errors. Resolve those, or explicitly use --allow-provisional.')
   for name in z.namelist():
    if not name.startswith('report/') or '..' in Path(name).parts:raise ValueError('Unsafe report entry')
    payloads.append((exp+'/'+name,z.read(name)))
 payloads.extend([('config.json',(BASE/'config.json').read_bytes()),('DESIGN_CHANGES.json',(BASE/'DESIGN_CHANGES.json').read_bytes())])
 temp=a.output.with_suffix('.zip.partial')
 with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED) as z:
  for name,data in payloads:z.writestr(name,data)
 temp.replace(a.output)
 digest=hashlib.sha256(a.output.read_bytes()).hexdigest()
 a.output.with_suffix('.zip.sha256').write_text(f'{digest}  {a.output.name}\n')
 print(json.dumps(completion,indent=2));print('Exported:',a.output,'bytes',a.output.stat().st_size)
if __name__=='__main__':main()
