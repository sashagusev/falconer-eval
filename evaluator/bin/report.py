#!/usr/bin/env python3
"""Print one line per scored run of a task: Track A verdict, cost against the published
program, headline accuracy next to the published program's.   usage: report.py RESULTS/TASK ROOT/tasks/TASK"""
import glob
import json
import os
import sys

res, task = sys.argv[1], sys.argv[2]


def load(p):
    try:
        return json.load(open(p))
    except Exception:
        return None


print('%-8s %-12s %-10s %9s %9s %9s %9s   %s' % ('set', 'run', 'matches', 'wall_s', 'speed-up', 'peak_MB', 'mem ratio', 'accuracy headline (submission | published program)'))
for d in sorted(glob.glob(os.path.join(res, '*', 'track*'))):
    s = load(os.path.join(d, 'score.json'))
    st, run = d.split(os.sep)[-2:]
    if s is None:
        print('%-8s %-12s %s' % (st, run, 'NOT SCORED (see score.err / run.log)'))
        continue
    e, p, a = s.get('equivalence') or {}, s.get('performance') or {}, (s.get('accuracy') or {}).get('headline')
    r = load(os.path.join(task, 'expected', st, 'reference', 'score.json')) or {}
    ra = (r.get('accuracy') or {}).get('headline')
    m = 'no rule' if not e else ('yes' if e.get('pass') else 'NO')
    f = lambda v: '' if v is None else ('%.4g' % v)       # noqa: E731
    print('%-8s %-12s %-10s %9s %9s %9s %9s   %s | %s' % (st, run, m, f(p.get('wall_s')), f(p.get('speedup_vs_reference')), f(p.get('max_rss_mb')),
                                                         f(p.get('memory_ratio_vs_reference')), json.dumps(a), json.dumps(ra)))
print('\nspeed-up and memory ratio are against the published program as RECORDED (expected/<set>/reference/perf.tsv);')
print('on other hardware re-measure the published program or use the calibration solution (evaluator/JUDGING.md, "Comparing run times").')
