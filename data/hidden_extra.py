#!/usr/bin/env python3
"""Held-out input files that no name pattern can find: TWAS weight files of genes that only
the held-out gene lists (panels/<PANEL>.test.pos) refer to.  Prints their paths relative to
the evaluation directory.   usage: hidden_extra.py EVAL_DIR > hidden_extra.txt"""
import glob
import os
import sys

ev = sys.argv[1]
P = os.path.join(ev, 'data', 'twas', 'panels')


def wgt(path):
    with open(path) as f:
        head = f.readline().split()
        k = head.index('WGT')
        return set(line.split()[k] for line in f if line.strip())


for test in sorted(glob.glob(os.path.join(P, '*.test.pos'))):
    panel = os.path.basename(test)[:-len('.test.pos')]
    seen = set()
    for other in glob.glob(os.path.join(P, panel + '.*.pos')):
        if not other.endswith(('.test.pos', '.all.pos')):
            seen |= wgt(other)
    for w in sorted(wgt(test) - seen):
        if os.path.exists(os.path.join(P, w)):
            print(os.path.join('data', 'twas', 'panels', w))
