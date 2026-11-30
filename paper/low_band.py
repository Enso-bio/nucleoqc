#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Why are spectra with weak nucleobase (0.1-2 % of base peak) identified MORE often than controls (<0.1 %)?
(Figure 3, excess at 0.1-2 %.)

Re-reads the same three chunks of the contaminated files searched with Sage (identifications.py --one-step), aligns
them with ids_spectra_1p.tsv by index, and adds per-spectrum features: base-peak intensity, total ion current, number
of peaks and the lowest recorded peak relative to the base peak (dynamic range). Needs network access to PRIDE.
The analysis is in low_band_analysis.py and absolute_intensity.py.

Usage: python low_band.py            -> low_band_spectra.tsv"""
import os, collections
import numpy as np
import atlas
import nucleic_census as C


def mgf(txt):
    i, j = txt.find('BEGIN IONS'), txt.rfind('END IONS')
    out = []
    if i < 0 or j < i:
        return out
    for blk in txt[i:j].split('BEGIN IONS')[1:]:
        mz, it, pmz = [], [], 0.0
        for l in blk.split('\n'):
            l = l.strip()
            if not l:
                continue
            if l[0].isdigit():
                p = l.split()
                if len(p) >= 2:
                    try:
                        mz.append(float(p[0])); it.append(float(p[1]))
                    except ValueError:
                        pass
            elif l.startswith('PEPMASS='):
                try:
                    pmz = float(l[8:].split()[0])
                except (ValueError, IndexError):
                    pass
        if len(mz) >= 10 and pmz > 0:
            m = np.array(mz); o = np.argsort(m)
            out.append({'mz': m[o], 'it': np.array(it)[o], 'pmz': pmz})
    return out


def download(project, fn):   # same chunks and parsing as identifications.download
    fs = [x for x in atlas.eligible_files(project) if x[0] == fn]
    if not fs:
        return []
    n, size, fmt, url = fs[0]
    offs = [int(size * f) for f in (0.25, 0.5, 0.75)] if size > 4 * atlas.CHUNK else [0]
    spectra = []
    for a in offs:
        t = C.byte_range(url, a, min(size - 1, a + atlas.CHUNK - 1)).decode('latin-1')
        spectra += mgf(t) if fmt == 'mgf' else (atlas.mzml_spectra(t) or [])
    for s in spectra:
        s['low'] = s['mz'][s['mz'] < 380]; s['esc'] = s['mz'][:0]
    C.recalibrate(spectra)
    return spectra


if __name__ == '__main__':
    A = [l.split('\t') for l in open('identifications_1p.tsv', encoding='utf-8').read().split('\n') if l]
    ca = A[0]; A = [dict(zip(ca, r)) for r in A[1:]]
    contaminated = {(a['project'], a['file']) for a in A if a['group'] == 'contaminated' and float(a['id_rate_all']) >= 0.02}
    S = collections.defaultdict(list)
    for l in open('ids_spectra_1p.tsv', encoding='utf-8').read().split('\n')[1:]:
        c = l.split('\t')
        if len(c) == 8 and (c[0], c[1]) in contaminated:
            S[(c[0], c[1])].append((int(c[2]), float(c[3]), float(c[5]), int(c[6])))
    OUT = 'low_band_spectra.tsv'
    done = set()
    if os.path.exists(OUT):
        done = {tuple(l.split('\t')[:2]) for l in open(OUT, encoding='utf-8').read().split('\n')[1:] if l}
    else:
        open(OUT, 'w', encoding='utf-8').write('project\tfile\tindex\tpmz\tnb\tid\tbase_peak\ttic\tn_peaks\tmin_rel_intensity\n')
    for k in sorted(contaminated):
        if k in done:
            continue
        spectra = download(*k)
        rows = S[k]
        ok = sum(1 for i, pmz, nb, ide in rows if i < len(spectra) and abs(spectra[i]['pmz'] - pmz) < 0.01)
        print('%s %s: %d spectra re-read, %d in the table, %d aligned' % (k[0], k[1][:40], len(spectra), len(rows), ok), flush=True)
        if ok < 0.98 * len(rows):
            print('   insufficient alignment, skipped', flush=True); continue
        with open(OUT, 'a', encoding='utf-8') as f:
            for i, pmz, nb, ide in rows:
                s = spectra[i]; bp = s['it'].max(); pos = s['it'][s['it'] > 0]
                f.write('%s\t%s\t%d\t%.4f\t%.5f\t%d\t%.4g\t%.4g\t%d\t%.6f\n'
                        % (k[0], k[1], i, pmz, nb, ide, bp, s['it'].sum(), len(s['mz']), pos.min() / bp if len(pos) else 1))
