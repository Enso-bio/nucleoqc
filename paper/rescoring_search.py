#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Rescoring of the Sage identifications (Methods: software rescue (5); Results: rescoring; Table S12).

Repeats the one-step sharded Sage search of identifications.py on the same human files and chunks, but keeps the two
best PSMs per spectrum and shard and all Sage features. For each spectrum it keeps the best PSM over all shards and
recomputes delta_next over all shards (the Sage value is per shard). The hyperscore target-decoy result is compared
with ids_spectra_1p.tsv for every file. If pride_ftp_locations.json exists (pride_ftp_locations.py), file locations
are taken from it instead of the PRIDE API.

Usage: python rescoring_search.py SAGE_EXE FASTA      -> rescoring_psms.tsv (compressed as rescoring_psms.tsv.gz)"""
import sys, os, re, json, subprocess, zlib
import numpy as np

SAGE, FASTA = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0], SAGE, FASTA, '--one-step']
import identifications as I          # same reading, recalibration, mzML writing and Sage configuration
import nucleic_census as C
import atlas

if os.path.exists('pride_ftp_locations.json'):
    _URLS = json.load(open('pride_ftp_locations.json', encoding='utf-8'))
    _eligible = atlas.eligible_files

    def _eligible_cached(acc):
        fs = [(k.split('|', 1)[1], t, 'mgf' if k.lower().endswith('.mgf') else 'mzml', u)
              for k, (u, t) in _URLS.items() if k.startswith(acc + '|')]
        return fs or _eligible(acc)
    atlas.eligible_files = _eligible_cached

OUT = 'rescoring_psms.tsv'
FIELDS = ['peptide', 'proteins', 'label', 'expmass', 'calcmass', 'charge', 'peptide_len', 'missed_cleavages',
          'isotope_error', 'precursor_ppm', 'fragment_ppm', 'hyperscore', 'delta_next', 'rt', 'matched_peaks',
          'longest_b', 'longest_y', 'longest_y_pct', 'matched_intensity_pct', 'scored_candidates', 'poisson',
          'ms2_intensity']


def search(base, n_spec, phospho, label_mass):
    """Sharded search keeping 2 PSMs per shard; per spectrum the best PSM (dict) with delta_next over all shards."""
    n = 8 if phospho else 2
    psm = [[] for _ in range(n_spec)]
    for k, fa in enumerate(I.shards(n)):
        out = '%s_r%d' % (base, k)
        res = os.path.join(out, 'results.sage.tsv')
        if not os.path.exists(res):
            json.dump(I.config(base + '.mzML', out, phospho, label_mass, fasta=fa, extra={'report_psms': 2}), open(out + '.json', 'w'))
            r = subprocess.run([SAGE, out + '.json', '--disable-telemetry-i-dont-want-to-improve-sage'], capture_output=True, text=True)
            if r.returncode != 0 or not os.path.exists(res):
                print('   shard %d failed: %s' % (k, r.stderr[-300:]), flush=True)
                return None
        lines = open(res, encoding='utf-8').read().split('\n'); J = {c: i for i, c in enumerate(lines[0].split('\t'))}
        for l in lines[1:]:
            if not l:
                continue
            c = l.split('\t'); idx = int(re.search(r'(\d+)$', c[J['scannr']]).group(1))
            d = {f: c[J[f]] for f in FIELDS if f in J}
            d['hyperscore'] = float(d['hyperscore']); d['scored_candidates'] = float(d['scored_candidates']); d['shard'] = k
            psm[idx].append(d)
    best = []
    for cands in psm:
        if not cands:
            best.append(None); continue
        cands.sort(key=lambda d: -d['hyperscore'])
        b = dict(cands[0])
        b['delta_next'] = b['hyperscore'] - (cands[1]['hyperscore'] if len(cands) > 1 else 0.0)
        b['scored_candidates'] = sum(d['scored_candidates'] for d in cands if d['shard'] != b['shard']) + b['scored_candidates']
        best.append(b)
    return best


def tdc(best):
    """Hyperscore target-decoy competition, 1 % spectrum FDR (as identifications.sharded_search)."""
    h = np.array([b['hyperscore'] if b else -np.inf for b in best]); target = np.array([bool(b) and b['label'] == '1' for b in best])
    ok = np.isfinite(h); o = np.argsort(-h[ok], kind='stable'); idxs = np.where(ok)[0][o]
    t = np.cumsum(target[idxs]); d = np.cumsum(~target[idxs])
    q = np.minimum.accumulate((d / np.maximum(t, 1))[::-1])[::-1]
    ident = np.zeros(len(best), bool); ident[idxs] = target[idxs] & (q <= 0.01)
    return ident


if __name__ == '__main__':
    rows = [l.split('\t') for l in open('atlas.tsv', encoding='utf-8').read().split('\n') if l]
    header = rows[0]; IX = {k: i for i, k in enumerate(header)}
    meta = {(r[0], r[IX['file']]): r for r in rows[1:] if len(r) == len(header)}
    Z = np.load('impact_spectra.npz')
    tasks = []
    for k in Z.files:
        g, p, fn = k.split('|')
        r = meta[(p, fn)]
        if r[IX['organism']].startswith('Homo sapiens') and ';' not in r[IX['organism']]:
            tasks.append((g, p, fn, r[IX['phospho_enrichment']] == '1'))
    previous = {}
    for l in open('ids_spectra_1p.tsv', encoding='utf-8').read().split('\n')[1:]:
        c = l.split('\t')
        if len(c) == 8:
            previous.setdefault((c[0], c[1]), []).append((float(c[3]), int(c[6]), float(c[7])))
    done = set()
    if os.path.exists(OUT):
        done = {tuple(l.split('\t')[1:3]) for l in open(OUT, encoding='utf-8').read().split('\n')[1:] if l}
    else:
        open(OUT, 'w', encoding='utf-8').write('\t'.join(['group', 'project', 'file', 'phospho_enrichment', 'labelling', 'index', 'pmz', 'z',
                                                          'nb', 'id_hyperscore', 'shard'] + FIELDS) + '\n')
    print('%d human files, %d done' % (len(tasks), len(done)), flush=True)
    for g, p, fn, phospho in tasks:
        if (p, fn) in done or (p, fn) not in previous:
            continue
        base = os.path.join(I.WORK, '%s_%d' % (p, zlib.crc32(fn.encode()) % 100000))
        spectra = I.download(p, fn)
        V = previous[(p, fn)]
        if len(spectra) != len(V) or max(abs(s['pmz'] - v[0]) for s, v in zip(spectra, V)) > 0.01:
            print('  %s %s: re-read spectra do not match (%d vs %d), skipped' % (p, fn, len(spectra), len(V)), flush=True); continue
        nb = np.array([max(C.rel(s, C.BASES['A']), C.rel(s, C.BASES['G'])) for s in spectra])
        lab, mass = I.labelling(spectra)
        I.write_mzml(spectra, base + '.mzML')
        best = search(base, len(spectra), phospho, mass)
        if best is None:
            print('  Sage failed', p, fn, flush=True); continue
        ident = tdc(best)
        old = np.array([v[1] for v in V], bool)
        print('%-12s %s %-36s phospho=%d n=%d | ID hyperscore %.1f %% (before %.1f %%; %d spectra differ)'
              % (g, p, fn[:36], phospho, len(spectra), 100 * ident.mean(), 100 * old.mean(), int((ident != old).sum())), flush=True)
        with open(OUT, 'a', encoding='utf-8') as f:
            for i, s in enumerate(spectra):
                b = best[i] or {}
                f.write('\t'.join([g, p, fn, str(int(phospho)), lab, str(i), '%.4f' % s['pmz'], str(s['z']), '%.6f' % nb[i],
                                   str(int(ident[i])), str(b.get('shard', ''))] + [str(b.get(c, '')) for c in FIELDS]) + '\n')
    print('END', flush=True)
