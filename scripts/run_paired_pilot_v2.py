#!/usr/bin/env python3
import argparse,csv,os,random,statistics,subprocess,time
from collections import defaultdict

def q(v,p):
    v=sorted(v)
    if not v:return float('nan')
    x=(len(v)-1)*p;i=int(x);f=x-i
    return v[i] if i+1==len(v) else v[i]*(1-f)+v[i+1]*f

def run_one(binpath,args,cpu):
    cmd=[binpath]+args
    if cpu is not None: cmd=['taskset','-c',str(cpu)]+cmd
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode:
        raise RuntimeError(f"command failed ({p.returncode}): {' '.join(cmd)}\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}")
    lines=[x for x in p.stdout.strip().splitlines() if x.strip()]
    return next(csv.DictReader(lines[-2:]))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--bin',default='./build/bcov_pilot')
    ap.add_argument('--sizes',nargs='+',type=int,default=[4096,6144,8192,12288,16384,20480,24576])
    ap.add_argument('--datasets',nargs='+',default=['dependent'])
    ap.add_argument('--operations',nargs='+',default=['insert'])
    ap.add_argument('--distance-modes',nargs='+',default=['cached'])
    ap.add_argument('--seeds',type=int,default=5)
    ap.add_argument('--repeats',type=int,default=5)
    ap.add_argument('--base-seed',type=int,default=20261005)
    ap.add_argument('--cpu',type=int,default=0)
    ap.add_argument('--cooldown',type=float,default=0.0)
    ap.add_argument('--out-prefix',default='paired_v2')
    ns=ap.parse_args();cpu=None if ns.cpu<0 else ns.cpu

    # Same seed_index uses the same RNG stream at every n.  Because gen_dataset
    # is prefix-deterministic, initial samples are nested across sizes.
    pairs=[]
    for dataset in ns.datasets:
      for n in ns.sizes:
       for si in range(ns.seeds):
        seed=ns.base_seed+997*si
        for op in ns.operations:
         for dm in ns.distance_modes:
          for rep in range(ns.repeats):
           pairs.append((dataset,n,si,seed,op,dm,rep))
    rng=random.Random(0xBC0F2027);rng.shuffle(pairs)

    raw=[]
    for pix,pair in enumerate(pairs,1):
        dataset,n,si,seed,op,dm,rep=pair
        order=['dynamic','incremental_scan']
        random.Random((seed<<8)^n^(rep<<2)^0x51A7).shuffle(order)
        for oi,method in enumerate(order):
            print(f"[{pix}/{len(pairs)} pair {oi+1}/2] n={n} seed={si} rep={rep} {method}",flush=True)
            row=run_one(ns.bin,['--n',str(n),'--dataset',dataset,'--method',method,'--operation',op,'--distance-mode',dm,'--seed',str(seed),'--instrument','0'],cpu)
            row.update(seed_index=si,repeat=rep,pair_index=pix,order_in_pair=oi)
            raw.append(row)
        if ns.cooldown: time.sleep(ns.cooldown)

    raw_path=ns.out_prefix+'_raw.csv'
    with open(raw_path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(raw[0].keys()));w.writeheader();w.writerows(raw)

    # Exact equality per paired repetition.
    paired=defaultdict(dict)
    for r in raw:
        k=(r['dataset'],int(r['n']),r['operation'],r['distance_mode'],int(r['seed_index']),int(r['repeat']))
        paired[k][r['method']]=r['checksum']
    bad=[(k,v) for k,v in paired.items() if len(v)!=2 or len(set(v.values()))!=1]
    if bad: raise RuntimeError('checksum mismatch: '+repr(bad[:2]))

    cells=defaultdict(list)
    for r in raw:
        k=(r['dataset'],int(r['n']),r['operation'],r['distance_mode'],int(r['seed_index']),r['method'])
        cells[k].append(r)
    per=[]
    diag_fields=['cpu_efficiency','minflt_delta','majflt_delta','nvcsw_delta','nivcsw_delta','load1_before','load1_after']
    for k,rs in sorted(cells.items()):
        dataset,n,op,dm,si,method=k
        times=[float(x['update_s']) for x in rs]; builds=[float(x['build_s']) for x in rs]; peaks=[float(x['peak_rss_mib']) for x in rs]
        d=dict(dataset=dataset,n=n,operation=op,distance_mode=dm,seed_index=si,method=method,repeats=len(rs),
               update_median_s=statistics.median(times),update_q1_s=q(times,.25),update_q3_s=q(times,.75),update_iqr_s=q(times,.75)-q(times,.25),
               build_median_s=statistics.median(builds),peak_rss_median_mib=statistics.median(peaks),checksum=rs[0]['checksum'])
        for fld in diag_fields:
            if fld in rs[0]: d[fld+'_median']=statistics.median(float(x[fld]) for x in rs)
        per.append(d)
    # attach paired ratio at seed level
    lookup={(r['dataset'],r['n'],r['operation'],r['distance_mode'],r['seed_index'],r['method']):r for r in per}
    for r in per:
        if r['method']=='dynamic':
            s=lookup[(r['dataset'],r['n'],r['operation'],r['distance_mode'],r['seed_index'],'incremental_scan')]
            r['scan_over_dynamic']=s['update_median_s']/r['update_median_s']
        else:r['scan_over_dynamic']=''
    ps=ns.out_prefix+'_per_seed.csv'
    fields=[]
    for r in per:
        for k in r:
            if k not in fields:fields.append(k)
    with open(ps,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(per)

    groups=defaultdict(list)
    for r in per: groups[(r['dataset'],r['n'],r['operation'],r['distance_mode'],r['method'])].append(r)
    summary=[]
    for k,rs in sorted(groups.items()):
        dataset,n,op,dm,method=k; meds=[x['update_median_s'] for x in rs]
        d=dict(dataset=dataset,n=n,operation=op,distance_mode=dm,method=method,seeds=len(rs),repeats_per_seed=rs[0]['repeats'],
               update_median_across_seeds_s=statistics.median(meds),dataset_q1_s=q(meds,.25),dataset_q3_s=q(meds,.75),
               timing_iqr_median_s=statistics.median(x['update_iqr_s'] for x in rs),
               build_median_across_seeds_s=statistics.median(x['build_median_s'] for x in rs),peak_rss_median_mib=statistics.median(x['peak_rss_median_mib'] for x in rs))
        if method=='dynamic':
            vals=[x['scan_over_dynamic'] for x in rs]
            d.update(scan_over_dynamic_median=statistics.median(vals),scan_over_dynamic_min=min(vals),scan_over_dynamic_max=max(vals))
        summary.append(d)
    sm=ns.out_prefix+'_summary.csv';fields=[]
    for r in summary:
        for k in r:
            if k not in fields:fields.append(k)
    with open(sm,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(summary)
    print(f'wrote {raw_path}, {ps}, {sm}; paired checksums agree')

if __name__=='__main__':main()
