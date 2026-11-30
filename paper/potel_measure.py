#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Potel et al. 2018 (PXD008289): nucleobase metric in a controlled comparison of sample preparations
(Methods: controlled protocol comparison; Results: nuclease section; Table S13).

The authors deposited their MaxQuant output in folders named by protocol (Human: Std / Opt protocol; E. coli: std,
std+prec, opt). The raw files are 1-4 GB each and the PRIDE FTP delivered <1 MB/s, so the MS2 peak lists are read from
the deposited Andromeda peak lists (MaxQuant_output_MSviewer.zip, allSpectra.HCD.FTMS.iso_*.apl), streamed member by
member from the remote zip, and identifications from msmsScans.txt (MaxQuant_output_txtfiles.zip). Metrics are
computed with nucleoqc.metrics.measure, as in the tool. Needs network access to PRIDE.

Usage: python potel_measure.py      -> potel_runs.tsv, potel_spectra.tsv (compressed as potel_spectra.tsv.gz)"""
import os, io, re, threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from nucleoqc import metrics as M
import remote_zip as Z

BASE = 'https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/02/PXD008289/'
OUT_RUNS, OUT_SPEC = 'potel_runs.tsv', 'potel_spectra.tsv'
_RE_IDX = re.compile(r'Index:\s*(\d+)')
lock = threading.Lock()


def apl(fh):
    """Parse an Andromeda peak list stream; returns {scan: spectrum} (first occurrence of each scan)."""
    out = {}
    s = None
    for raw in io.TextIOWrapper(fh, encoding='latin-1'):
        l = raw.strip()
        if not l:
            continue
        if l == 'peaklist start':
            s = {'mz': [], 'it': [], 'pmz': 0.0, 'z': 0, 'scan': -1}
        elif l == 'peaklist end':
            if s and s['scan'] >= 0 and s['scan'] not in out and len(s['mz']) >= 10:
                m = np.array(s['mz']); o = np.argsort(m)
                out[s['scan']] = {'mz': m[o], 'it': np.array(s['it'])[o], 'pmz': s['pmz'], 'z': s['z'], 'scan': s['scan']}
            s = None
        elif s is not None:
            if l[0].isdigit():
                p = l.split('\t')
                if len(p) >= 2:
                    s['mz'].append(float(p[0])); s['it'].append(float(p[1]))
            elif l.startswith('mz='):
                s['pmz'] = float(l[3:])
            elif l.startswith('charge='):
                s['z'] = int(l[7:])
            elif l.startswith('header='):
                m = _RE_IDX.search(l)
                s['scan'] = int(m.group(1)) if m else -1
    return out


def one(folder):
    protocol, run = folder.split('/')[-2], folder.split('/')[-1]
    zv = Z.open_zip(BASE + 'MaxQuant_output_MSviewer.zip')
    spec = {}
    for i in zv.infolist():
        if i.filename.startswith('MaxQuant_output_MSviewer/' + folder + '/') and '.iso_' in i.filename and i.filename.endswith('.apl'):
            for k, v in apl(zv.open(i)).items():
                spec.setdefault(k, v)
    scans = sorted(spec)
    spectra = [spec[k] for k in scans]
    if not spectra:
        print('%s: no .apl peak lists in the zip, skipped' % folder, flush=True)
        return
    zt = Z.open_zip(BASE + 'MaxQuant_output_txtfiles.zip')
    ms = [i for i in zt.infolist() if i.filename == 'MaxQuant_output/%s/txt/msmsScans.txt' % folder][0]
    lines = zt.read(ms).decode('latin-1').split('\n')
    J = {c: k for k, c in enumerate(lines[0].rstrip('\r').split('\t'))}
    ident, n_ms2 = {}, 0
    for l in lines[1:]:
        c = l.rstrip('\r').split('\t')
        if len(c) < len(J):
            continue
        n_ms2 += 1
        ident[int(c[J['Scan number']])] = c[J['Identified']] == '+'
    r = M.measure(spectra)
    nb = r['nb_per_spectrum']
    ide = np.array([ident.get(k, False) for k in scans])
    with lock:
        with open(OUT_RUNS, 'a', encoding='utf-8') as f:
            f.write('\t'.join(str(x) for x in [folder.split('/')[0], protocol, run, n_ms2, len(spectra), r.get('valid'), r.get('reason', ''),
                                                '%.3f' % r.get('cov136', 0), '%.3f' % r.get('hires', 0), '%.2f' % r.get('ppm', 0),
                                                '%.5f' % r.get('nb10', 0), '%.5f' % r.get('nb30', 0), '%.5f' % r.get('nb2', 0),
                                                r.get('verdict'), r.get('type', ''), '%.4f' % r.get('rna_fragments', 0),
                                                '%.4f' % r.get('dna_fragments', 0), '%.4f' % r.get('estimated_loss', 0), '%.4f' % ide.mean()]) + '\n')
        with open(OUT_SPEC, 'a', encoding='utf-8') as f:
            for k, s, x, e in zip(scans, spectra, nb, ide):
                f.write('%s\t%d\t%.4f\t%d\t%.5f\t%d\n' % (run, k, s['pmz'], s['z'], x, e))
    print('%-6s %-14s %-48s MS2 %6d peak lists %6d nb10 %6.2f %% %-13s ID %4.1f %%'
          % (folder.split('/')[0], protocol, run, n_ms2, len(spectra), 100 * r.get('nb10', 0), r.get('verdict'), 100 * ide.mean()), flush=True)


if __name__ == '__main__':
    zt = Z.open_zip(BASE + 'MaxQuant_output_txtfiles.zip')
    folders = sorted({i.filename[len('MaxQuant_output/'):-len('/txt/msmsScans.txt')] for i in zt.infolist()
                      if i.filename.endswith('/txt/msmsScans.txt')})
    done = set()
    if os.path.exists(OUT_RUNS):
        done = {l.split('\t')[2] for l in open(OUT_RUNS, encoding='utf-8').read().split('\n')[1:] if l}
    else:
        open(OUT_RUNS, 'w', encoding='utf-8').write('organism\tprotocol\trun\tn_ms2\tn_peak_list\tvalid\treason\tcoverage_136\tresolution_score\t'
                                                    'ppm\tnb10\tnb30\tnb2\tverdict\ttype\trna_fragments\tdna_fragments\testimated_loss\tid_rate_maxquant\n')
        open(OUT_SPEC, 'w', encoding='utf-8').write('run\tscan\tpmz\tz\tnb\tid\n')
    pending = [c for c in folders if c.split('/')[-1] not in done]
    print('%d folders, %d pending' % (len(folders), len(pending)), flush=True)
    with ThreadPoolExecutor(2) as ex:
        for c, fut in [(c, ex.submit(one, c)) for c in pending]:
            try:
                fut.result()
            except Exception as e:
                print('ERROR', c, repr(e), flush=True)
    print('END', flush=True)
