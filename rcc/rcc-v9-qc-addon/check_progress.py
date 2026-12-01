"""Read only small indexes; never scan or extract fit archives."""
import argparse,collections,os
from common import config,work,task_map,attempts_per_task,read,region_summary_dir

def main():
    p=argparse.ArgumentParser();p.add_argument('--experiment',choices=['reference_size','divergence','both'],default='both');a=p.parse_args()
    for experiment in (['reference_size','divergence'] if a.experiment=='both' else [a.experiment]):
        os.environ['RCC_EXPERIMENT']=experiment;c=config();tasks=task_map();total=0;done=0;by=collections.Counter()
        print('\nExperiment:',experiment,'\nResults:',work())
        for region in range(1,c['simulation']['n_regions']+1):
            count=0;statuses=collections.Counter()
            for t in [x for x in tasks if x['region']==region]:
                f=work()/'archives'/f"task_{t['task']:04d}.json"
                if not f.exists():continue
                idx=read(f);done+=bool(idx['complete'])
                for key,record in idx['records'].items():
                    if not key.startswith('fits/'):continue
                    m=record['metadata'];count+=1;statuses[m['status']]+=1;by[(m['method'],m['status'])]+=1
            total+=count;expected=len([x for x in tasks if x['region']==region])*attempts_per_task()
            print(f'Region {region:03d}: LD summary {"present" if (region_summary_dir(region)/"complete.json").exists() else "pending"}; saved {count}/{expected}; {dict(statuses)}')
        print('Finished task archives:',done,'/',len(tasks));print('Saved method attempts:',total,'/',len(tasks)*attempts_per_task());print('By method/status:',dict(by))
if __name__=='__main__':main()
