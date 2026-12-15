#!/usr/bin/env python3
"""Standard-library, untimed audit of the paper's paired insertion CSVs."""
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / 'data' / 'paired_insert'

def load(name):
    with (ROOT / name).open(newline='') as f:
        return list(csv.DictReader(f))

def check_close(a, b, label):
    assert math.isclose(float(a), float(b), rel_tol=1e-8, abs_tol=2e-7), (label, a, b)

def main():
    raw = load('optimized_chunked_insert_raw.csv')
    per = load('optimized_chunked_insert_per_seed.csv')
    summaries = load('optimized_chunked_insert_summary.csv')
    assert len(raw) == 250 and len(per) == 50 and len(summaries) == 10
    paired = defaultdict(dict)
    grouped = defaultdict(list)
    for row in raw:
        assert row['dataset'] == 'dependent' and row['operation'] == 'insert' and row['distance_mode'] == 'cached'
        assert row['chunk_size'] == '16' and row['Nmax_cert'] == '32768'
        pairkey = (row['n'], row['seed_index'], row['repeat'])
        assert row['method'] not in paired[pairkey], ('duplicate method', pairkey)
        paired[pairkey][row['method']] = row['checksum']
        groupkey = (row['n'], row['seed_index'], row['method'])
        grouped[groupkey].append(row)
    assert len(paired) == 125
    for key, pair in paired.items():
        assert set(pair) == {'dynamic', 'incremental_scan'}, key
        assert pair['dynamic'] == pair['incremental_scan'], key
    idx = {(row['n'], row['seed_index'], row['method']):row for row in per}
    assert len(idx) == 50
    for key, runs in grouped.items():
        assert len(runs) == 5
        m = statistics.median(float(r['update_s']) for r in runs)
        check_close(m, idx[key]['update_median_s'], ('per-seed update',key))
        check_close(statistics.median(float(r['build_s']) for r in runs),idx[key]['build_median_s'],('per-seed build',key))
        check_close(statistics.median(float(r['peak_rss_mib']) for r in runs),idx[key]['peak_rss_median_mib'],('per-seed RSS',key))
    for s in summaries:
        n, method = s['n'], s['method']
        subset = [p for p in per if p['n']==n and p['method']==method]
        assert len(subset)==5 and int(s['seeds'])==5 and int(s['repeats_per_seed'])==5
        for out_key, in_key in [('update_median_across_seeds_s','update_median_s'),('build_median_across_seeds_s','build_median_s'),('peak_rss_median_mib','peak_rss_median_mib')]:
            check_close(statistics.median(float(p[in_key]) for p in subset),s[out_key],(n,method,out_key))
        if method == 'dynamic':
            speedups=[]
            for p in subset:
                scan=idx[(n,p['seed_index'],'incremental_scan')]
                speedups.append(float(scan['update_median_s'])/float(p['update_median_s']))
            check_close(statistics.median(speedups),s['scan_over_dynamic_median'],(n,'speedup median'))
            check_close(min(speedups),s['scan_over_dynamic_min'],(n,'speedup min'))
            check_close(max(speedups),s['scan_over_dynamic_max'],(n,'speedup max'))
            print(f"n={int(n):5d}: dynamic={float(s['update_median_across_seeds_s']):.3f}s, "
                  f"paired speedup={statistics.median(speedups):.2f}x, "
                  f"peak RSS={float(s['peak_rss_median_mib'])/1024:.2f} GiB")
    print('PASS: 250 raw rows; 125 exact-matching pairs; 50 per-seed records; 10 summary rows.')

if __name__ == '__main__':
    main()
