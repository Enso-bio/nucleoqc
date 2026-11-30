#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Finds the HTTPS location and size of the human files of the identification analysis without the PRIDE API
(used for rescoring_search.py while the API was down): probes
https://ftp.pride.ebi.ac.uk/pride/data/archive/YEAR/MONTH/PXD/file from the year before submission onwards.
Writes pride_ftp_locations.json {project|file: [url, bytes]}; rescoring_search.py uses it when present.
Usage: python pride_ftp_locations.py"""
import json, os, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor
import numpy as np

BASE = 'https://ftp.pride.ebi.ac.uk/pride/data/archive/%d/%02d/%s/%s'
OUT = 'pride_ftp_locations.json'
rows = [l.split('\t') for l in open('atlas.tsv', encoding='utf-8').read().split('\n') if l]
I = {k: i for i, k in enumerate(rows[0])}
year = {r[0]: int(r[I['year']]) for r in rows[1:] if len(r) == len(rows[0]) and r[I['year']].isdigit()}
org = {(r[0], r[I['file']]): r[I['organism']] for r in rows[1:] if len(r) == len(rows[0])}
keys = [k.split('|')[1:] for k in np.load('impact_spectra.npz').files]
keys = [(p, fn) for p, fn in keys if org.get((p, fn), '').startswith('Homo sapiens') and ';' not in org[(p, fn)]]
found = json.load(open(OUT, encoding='utf-8')) if os.path.exists(OUT) else {}


def head(u):
    try:
        with urllib.request.urlopen(urllib.request.Request(u, method='HEAD', headers={'User-Agent': 'nucleoqc'}), timeout=30) as r:
            return int(r.headers.get('Content-Length', 0))
    except Exception:
        return 0


def locate(p, fn):
    y0 = year.get(p, 2015)
    cand = [(y, m) for y in range(y0 - 1, y0 + 9) for m in range(1, 13)]
    with ThreadPoolExecutor(12) as ex:
        size = list(ex.map(lambda ym: head(BASE % (ym[0], ym[1], p, urllib.parse.quote(fn))), cand))
    for (y, m), t in zip(cand, size):
        if t:
            return BASE % (y, m, p, urllib.parse.quote(fn)), t
    return None


for p, fn in keys:
    k = p + '|' + fn
    if k in found:
        continue
    r = locate(p, fn)
    print(p, fn[:40], r, flush=True)
    if r:
        found[k] = r
        json.dump(found, open(OUT, 'w', encoding='utf-8'), indent=0)
print('%d of %d located' % (len([k for k in keys if '|'.join(k) in found]), len(keys)))
