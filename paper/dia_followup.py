#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Follow-up of dia_survey.tsv.

1. DIA files rejected as 'low-resolution MS2' although they record m/z 136: the resolution check of nucleoqc takes
   the most intense peak within +-0.2 Th of five reference ions, and in dense DIA spectra another ion is often more
   intense than y1 of K/R. Here an alternative score uses the peak nearest to each reference within +-0.02 Th
   (fraction within +-0.005 Th), and nb10 is computed anyway, with the random-match control (+0.37 Th).
2. Projects with contaminated DIA files: more files of the same project are measured to find DDA runs of the same
   samples, for a within-project DIA vs DDA comparison.
Usage: python dia_followup.py  -> dia_followup.tsv"""
import sys, os, re, csv, random
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from nucleoqc import pride, reading, metrics
import dia_survey as D

OUTPUT = 'dia_followup.tsv'
COLS = ['part', 'project', 'instrument', 'file', 'acquisition', 'isolation_width', 'n_ms2', 'cov136', 'hires',
        'hires_nearest', 'nb10', 'nb2', 'null_nb10', 'type', 'rna_fragments', 'dna_fragments', 'reason']
EXTRA_FILES = 8


def hires_nearest(spectra):
    ok = tot = 0
    for s in spectra:
        for m in metrics.REFS_RES:
            a, b = np.searchsorted(s['mz'], [m - 0.02, m + 0.02])
            if b > a:
                k = a + int(np.argmin(np.abs(s['mz'][a:b] - m)))
                tot += 1; ok += abs(s['mz'][k] - m) <= metrics.TOL
    return ok / tot if tot >= 100 else float('nan')


def full(project, instrument, f, part):
    name, size, fmt, url = f
    row = {'part': part, 'project': project, 'instrument': instrument[:40], 'file': name}
    try:
        chunks = pride.read_remote(url, size)
        sp = reading.parse(chunks, fmt)
    except Exception as e:
        row['reason'] = 'error: %s' % str(e)[:50]; return row
    w = D.isolation_widths(chunks) if fmt == 'mzml' else float('nan')
    pm = np.round([s['pmz'] for s in sp], 2)
    dia = (w >= 4) if w == w else (len(pm) >= 200 and len(set(pm)) / max(len(pm), 1) <= 0.05)
    row.update(acquisition='DIA' if dia else 'DDA', isolation_width=w, n_ms2=len(sp))
    if len(sp) < metrics.MIN_SPECTRA:
        row['reason'] = 'too few MS2 spectra'; return row
    r = metrics.measure(sp)                 # recalibrates in place; nb10 is computed whatever the validity
    row.update(cov136=r['cov136'], hires=r['hires'], hires_nearest=hires_nearest(sp), nb10=r['nb10'], nb2=r['nb2'],
               null_nb10=D.null_rate(sp, 0.10), reason=r.get('reason', ''))
    t, rf, df = metrics.nucleic_acid_type(sp)
    row.update(type=t, rna_fragments=rf, dna_fragments=df)
    return row


if __name__ == '__main__':
    rows = list(csv.DictReader(open('dia_survey.tsv', encoding='utf-8'), delimiter='\t'))
    out = open(OUTPUT, 'w', encoding='utf-8'); out.write('\t'.join(COLS) + '\n')
    write = lambda r: (out.write('\t'.join(D.fmt_val(r.get(c, '')) for c in COLS) + '\n'), out.flush(),
                       print(' '.join(D.fmt_val(r.get(c, '')) for c in COLS), flush=True))
    cache = {}
    files_of = lambda acc: cache.setdefault(acc, pride.files(acc))
    # part 1: DIA files rejected for resolution that record m/z 136
    for x in rows:
        if x['acquisition'] == 'DIA' and x['reason'].startswith('low-res') and float(x['cov136'] or 0) >= 0.5:
            f = {g[0]: g for g in files_of(x['project'])}[x['file']]
            write(full(x['project'], x['instrument'], f, 'resolution'))
    # part 2: more files of projects with a DIA file above nb10 1 %
    hot = sorted({x['project'] for x in rows if x['acquisition'] == 'DIA' and x['valid'] == 'True' and float(x['nb10']) > 0.01})
    for acc in hot:
        seen = {x['file'] for x in rows if x['project'] == acc}
        ins = [x['instrument'] for x in rows if x['project'] == acc][0]
        rest = [f for f in files_of(acc) if f[0] not in seen and 1.5e7 < f[1] < 1.2e10]
        for f in random.Random(acc).sample(rest, min(EXTRA_FILES, len(rest))):
            write(full(acc, ins, f, 'same project'))
