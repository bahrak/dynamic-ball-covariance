#!/usr/bin/env python3
import argparse,csv,random,subprocess,sys,statistics
from collections import defaultdict

def q(v,p):
    v=sorted(v); x=(len(v)-1)*p; i=int(x); f=x-i
    return v[i] if i+1==len(v) else v[i]*(1-f)+v[i+1]*f

def run(binpath,args,cpu):
    cmd=[binpath]+args
    if cpu is not None: cmd=['taskset','-c',str(cpu)]+cmd
    p=subprocess.run(cmd,text=True,capture_output=True)
    if p.returncode: raise RuntimeError(f"failed: {' '.join(cmd)}\n{p.stdout}\n{p.stderr}")
    ls=[x for x in p.stdout.splitlines() if x.strip()]
    return next(csv.DictReader(ls[-2:]))

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--bin',default='./build/bcov_sequence_compare')
    ap.add_argument('--mode',choices=['sliding','epoch'],default='sliding')
    ap.add_argument('--sizes',nargs='+',type=int,default=[4096,8192,16384]); ap.add_argument('--ops',type=int,default=50)
    ap.add_argument('--seeds',type=int,default=3); ap.add_argument('--base-seed',type=int,default=20261004)
    ap.add_argument('--datasets',nargs='+',default=['dependent']); ap.add_argument('--distance-modes',nargs='+',default=['cached'])
    ap.add_argument('--cpu',type=int,default=0); ap.add_argument('--out-prefix',default='sequence_pilot')
    ns=ap.parse_args(); cpu=None if ns.cpu<0 else ns.cpu
    jobs=[]
    for d in ns.datasets:
      for n in ns.sizes:
       for si in range(ns.seeds):
        seed=ns.base_seed+100000*n+997*si
        for dm in ns.distance_modes:
         for m in ('dynamic','incremental_scan'): jobs.append((d,n,si,seed,dm,m))
    random.Random(0x51D1).shuffle(jobs); timed=[]
    for i,(d,n,si,seed,dm,m) in enumerate(jobs,1):
        print(f"[{i}/{len(jobs)}] {ns.mode} n={n} seed={si} {m}",flush=True)
        args=['--mode',ns.mode,'--method',m,'--dataset',d,'--distance-mode',dm,'--n',str(n),'--seed',str(seed),'--instrument','0']
        if ns.mode=='sliding': args += ['--ops',str(ns.ops)]
        r=run(ns.bin,args,cpu); r['seed_index']=si; r['replay_only']='0'; timed.append(r)
    # Event-count replay: exact same executable/build/seed/trace; only counters toggled on.
    replays=[]
    for d in ns.datasets:
      for n in ns.sizes:
       for si in range(ns.seeds):
        seed=ns.base_seed+100000*n+997*si
        for dm in ns.distance_modes:
         args=['--mode',ns.mode,'--method','dynamic','--dataset',d,'--distance-mode',dm,'--n',str(n),'--seed',str(seed),'--instrument','1']
         if ns.mode=='sliding': args += ['--ops',str(ns.ops)]
         r=run(ns.bin,args,cpu); r['seed_index']=si; r['replay_only']='1'; replays.append(r)
    rows=timed+replays
    raw=ns.out_prefix+'_raw.csv'
    with open(raw,'w',newline='') as f:
        fields=[]
        for r in rows:
            for k in r:
                if k not in fields: fields.append(k)
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    pairs=defaultdict(dict)
    for r in timed: pairs[(r['dataset'],r['n'],r['distance_mode'],r['seed_index'])][r['method']]=r['checksum']
    bad=[x for x in pairs.items() if len(x[1])!=2 or len(set(x[1].values()))!=1]
    if bad: print('checksum mismatch',bad[:2],file=sys.stderr);return 2

    groups=defaultdict(list)
    for r in timed: groups[(r['dataset'],int(r['n']),r['distance_mode'],r['method'])].append(r)
    replay_groups=defaultdict(list)
    for r in replays: replay_groups[(r['dataset'],int(r['n']),r['distance_mode'])].append(r)
    summary=[]
    for key,rs in sorted(groups.items()):
        d,n,dm,m=key; total=[float(x['total_update_s']) for x in rs]; med=[float(x['median_s']) for x in rs]; p95=[float(x['p95_s']) for x in rs]; mx=[float(x['max_s']) for x in rs]; rss=[float(x['peak_rss_mib']) for x in rs]; builds=[float(x['build_s']) for x in rs]
        rr=replay_groups.get((d,n,dm),[])
        summary.append(dict(mode=ns.mode,dataset=d,n=n,distance_mode=dm,method=m,seeds=len(rs),operations=int(rs[0]['ops']),
            total_median_s=statistics.median(total),median_latency_across_traces_s=statistics.median(med),p95_latency_across_traces_s=statistics.median(p95),max_latency_median_s=statistics.median(mx),
            peak_rss_median_mib=statistics.median(rss),build_median_s=statistics.median(builds),
            replay_splits_median=statistics.median([int(x['splits']) for x in rr]) if (m=='dynamic' and rr) else '',
            replay_merges_median=statistics.median([int(x['merges']) for x in rr]) if (m=='dynamic' and rr) else '',
            replay_epoch_rebuilds_median=statistics.median([int(x['epoch_rebuilds']) for x in rr]) if (m=='dynamic' and rr) else ''))
    sm=ns.out_prefix+'_summary.csv'
    with open(sm,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0].keys()));w.writeheader();w.writerows(summary)
    print(f"wrote {raw}, {sm}; timed dynamic/scan checksums agree")
    return 0
if __name__=='__main__': raise SystemExit(main())
