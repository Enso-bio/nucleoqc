#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Real MS2 spectra of one phosphopeptide identified with and without nucleobase ions in the same file (PXD023674).

Reads the same chunks of the same file as rescoring_search.py (identifications.download: byte ranges from PRIDE,
recalibration), takes the spectra by their index in rescoring_psms.tsv.gz and annotates singly charged b and y ions
within 20 ppm (the Sage settings of the main search: fragment charge 1, ion index >= 2, 150 most intense peaks).
  A  mirror plot: the peptide identified without nucleobase (top) and with adenine as base peak (bottom)
  B  low-mass region of the contaminated spectrum: nucleobases, ribose and nucleotide fragments
  C  all identifications of this peptide in the two files: matched b/y ions against nucleobase intensity
Needs network access (about 24 MB from PRIDE).
Usage: python spectra_figure.py  -> spectra_figure.pdf, spectra_figure.png, spectra_figure_results.txt"""
import sys, os, gzip, json, re
import numpy as np

sys.argv = [sys.argv[0], 'sage', os.devnull]          # identifications.py reads SAGE and FASTA from argv at import
import nucleic_census as C
import atlas
import identifications as I
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PROJECT = 'PXD023674'
FILES = {'3b': 'Katy_phospho_3b_R.raw.-1.mgf', '2a': 'Katy_phospho__2a_R.raw.-1.mgf'}
PEPTIDE = 'C[+57.02146]GSGPVHISGQHLVAVEEDAES[+79.96633]EDEEEEDVK'
CLEAN, CONTAM = ('3b', 3780), ('3b', 3579)            # same file, same charge (4+), nucleobase 0 % and 100 %
TOL = 20e-6
PROTON, H2O = 1.007276, 18.010565
AA = {'G': 57.02146, 'A': 71.03711, 'S': 87.03203, 'P': 97.05276, 'V': 99.06841, 'T': 101.04768, 'C': 103.00919,
      'L': 113.08406, 'I': 113.08406, 'N': 114.04293, 'D': 115.02694, 'Q': 128.05858, 'K': 128.09496, 'E': 129.04259,
      'M': 131.04049, 'H': 137.05891, 'F': 147.06841, 'R': 156.10111, 'Y': 163.06333, 'W': 186.07931}
LOW = [('ribose', 97.02841), ('C', 112.05054), ('U', 113.03456), ('A', 136.06177), ('G', 152.05669),
       ('dCMP$-$H$_2$O', 290.05366), ('dTMP$-$H$_2$O', 305.05332), ('CMP$-$H$_2$O', 306.04857), ('UMP$-$H$_2$O', 307.03259),
       ('dAMP$-$H$_2$O', 314.06488), ('AMP/dGMP$-$H$_2$O', 330.06030), ('GMP$-$H$_2$O', 346.05472)]
PLACE = {'A': (-3, 86, 'right'), 'G': (3, 103, 'left'), 'UMP$-$H$_2$O': (-3, 9, 'right'),   # label offsets, panel B
         'GMP$-$H$_2$O': (3, 9, 'left')}
MIN_LOW = 0.01                                        # low-mass ions drawn in panel B if >= 1 % of base peak

# file locations as in rescoring_search.py (the PRIDE API may be down)
if os.path.exists('pride_ftp_locations.json'):
    _URLS = json.load(open('pride_ftp_locations.json', encoding='utf-8'))
    _eligible = atlas.eligible_files
    atlas.eligible_files = lambda acc: ([(k.split('|', 1)[1], t, 'mgf' if k.lower().endswith('.mgf') else 'mzml', u)
                                         for k, (u, t) in _URLS.items() if k.startswith(acc + '|')] or _eligible(acc))


def residues(pep):
    out = []
    for aa, mod in re.findall(r'([A-Z])(?:\[([+-][0-9.]+)\])?', pep):
        out.append(AA[aa] + (float(mod) if mod else 0.0))
    return np.array(out)


def fragments(pep):
    r = residues(pep); n = len(r)
    b = {'b%d' % i: r[:i].sum() + PROTON for i in range(2, n)}
    y = {'y%d' % i: r[n - i:].sum() + H2O + PROTON for i in range(2, n)}
    return {**b, **y}


def annotate(s, frag):
    """Fragments matched within TOL among the 150 most intense peaks: {name: (mz, relative intensity)}."""
    keep = np.sort(np.argsort(s['it'])[-150:])
    mz, it = s['mz'][keep], s['it'][keep] / s['it'].max()
    hit = {}
    for name, m in frag.items():
        j = np.where(np.abs(mz - m) <= m * TOL)[0]
        if len(j):
            k = j[np.argmax(it[j])]; hit[name] = (mz[k], it[k])
    return hit


lines = []
out = lambda t='': (print(t, flush=True), lines.append(t))

psm = [l.rstrip('\n').split('\t') for l in gzip.open('rescoring_psms.tsv.gz', 'rt', encoding='utf-8')]
H = {k: i for i, k in enumerate(psm[0])}
rows = [r for r in psm[1:] if len(r) == len(H) and r[H['project']] == PROJECT and r[H['peptide']] == PEPTIDE
        and r[H['id_hyperscore']] == '1' and r[H['label']] == '1']
spectra = {}
for key, fn in FILES.items():
    spectra[key] = I.download(PROJECT, fn)
    out('%s: %d spectra read' % (fn.split('_R.raw')[0][-2:], len(spectra[key])))

frag = fragments(PEPTIDE)
series = []
for r in rows:
    key = [k for k, f in FILES.items() if f == r[H['file']]][0]
    s = spectra[key][int(r[H['index']])]
    assert abs(s['pmz'] - float(r[H['pmz']])) < 0.01, 'spectrum index does not match the PSM table'
    nb = max(C.rel(s, C.BASES['A']), C.rel(s, C.BASES['G']))
    assert abs(nb - float(r[H['nb']])) < 1e-3
    series.append((key, int(r[H['index']]), int(r[H['charge']]), nb, len(annotate(s, frag)),
                   int(r[H['matched_peaks']]), float(r[H['hyperscore']])))
series.sort(key=lambda x: x[3])
out('\n%s, %d identifications (1 %% FDR) in the two files' % (PEPTIDE, len(series)))
out('   file index z  nucleobase  b/y matched here  Sage matched_peaks  hyperscore')
for x in series:
    out('   %-4s %5d  %d  %9.2f  %16d  %18d  %10.1f' % x)
nbv = np.array([x[3] for x in series]); mp = np.array([x[4] for x in series])
from scipy.stats import spearmanr
rho, p = spearmanr(nbv, mp)
out('   Spearman (nucleobase vs b/y matched here): rho %.2f, p %.2g' % (rho, p))
out('   same count as Sage in %d of %d spectra' % (sum(x[4] == x[5] for x in series), len(series)))

sc, sx = spectra[CLEAN[0]][CLEAN[1]], spectra[CONTAM[0]][CONTAM[1]]
hc, hx = annotate(sc, frag), annotate(sx, frag)
for lab, s, h in (('without nucleobase', sc, hc), ('with nucleobase', sx, hx)):
    base = s['mz'][np.argmax(s['it'])]
    out('\n%s: precursor m/z %.4f, %d peaks, base peak m/z %.4f, %d b/y ions matched (b %d, y %d)'
        % (lab, s['pmz'], len(s['mz']), base, len(h), sum(k[0] == 'b' for k in h), sum(k[0] == 'y' for k in h)))
out('\nlow-mass ions in the spectrum with nucleobase (relative to base peak, error in ppm):')
for name, m in LOW:
    j = np.argmin(np.abs(sx['mz'] - m))
    e = (sx['mz'][j] - m) / m * 1e6
    out('   %-14s %9.4f  %s' % (re.sub(r'[$_{}\\]', '', name).replace('-', '-'), m,
                                 '%5.1f %%  %+.1f ppm' % (100 * sx['it'][j] / sx['it'].max(), e) if abs(e) <= 20 else 'not detected'))
open('spectra_figure_results.txt', 'w', encoding='utf-8').write('\n'.join(lines) + '\n')

# ---------------------------------------------------------------- figure
RED, BLUE, GREY, GREEN = '#c0504d', '#2f6fbf', '0.65', '#3a8a3a'
fig = plt.figure(figsize=(7.2, 6.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], width_ratios=[1.25, 1], hspace=0.42, wspace=0.34)
ax = fig.add_subplot(gs[0, :])
for s, h, sign in ((sc, hc, 1), (sx, hx, -1)):
    rel = s['it'] / s['it'].max()
    ax.vlines(s['mz'], 0, sign * rel, color=GREY, lw=0.5)
    for name, (m, i) in h.items():
        ax.vlines(m, 0, sign * i, color=BLUE if name[0] == 'b' else RED, lw=0.9)
for name, m in (('A', 136.06177), ('G', 152.05669)):
    j = np.argmin(np.abs(sx['mz'] - m))
    if abs(sx['mz'][j] - m) <= m * TOL:
        i = sx['it'][j] / sx['it'].max()
        ax.vlines(sx['mz'][j], 0, -i, color=GREEN, lw=1.4)
        ax.text(sx['mz'][j] + (38 if name == 'A' else 22), -i, {'A': 'adenine', 'G': 'guanine'}[name], color=GREEN, fontsize=7, va='center')
ax.axhline(0, color='k', lw=0.6)
ax.set_xlim(90, 1550); ax.set_ylim(-1.12, 1.12)
ax.set_yticks([-1, -0.5, 0, 0.5, 1]); ax.set_yticklabels(['100', '50', '0', '50', '100'])
ax.set_ylabel('relative intensity (%)'); ax.set_xlabel('$m/z$')
ax.text(0.99, 0.97, 'no nucleobase: %d b/y ions, hyperscore %.0f' % (len(hc), [x[6] for x in series if x[1] == CLEAN[1]][0]),
        transform=ax.transAxes, ha='right', va='top', fontsize=7.5)
bname = 'guanine' if C.rel(sx, C.BASES['G']) >= C.rel(sx, C.BASES['A']) else 'adenine'
ax.text(0.99, 0.03, '%s is the base peak: %d b/y ions, hyperscore %.0f' % (bname, len(hx), [x[6] for x in series if x[1] == CONTAM[1]][0]),
        transform=ax.transAxes, ha='right', va='bottom', fontsize=7.5)
ax.plot([], [], color=BLUE, label='b ions'); ax.plot([], [], color=RED, label='y ions')
ax.plot([], [], color=GREEN, lw=1.4, label='nucleobase'); ax.plot([], [], color=GREY, label='unassigned')
ax.legend(fontsize=7, frameon=False, loc='upper left', ncol=2, bbox_to_anchor=(0.0, 1.02))
ax.set_title('CGSGPVHISGQHLVAVEEDAE(pS)EDEEEEDVK, 4+, same file (PXD023674)', fontsize=8.5)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.text(-0.075, 1.04, 'A', transform=ax.transAxes, fontsize=12, fontweight='bold')

bx = fig.add_subplot(gs[1, 0])
w = (sx['mz'] > 90) & (sx['mz'] < 360)
bx.vlines(sx['mz'][w], 0, 100 * sx['it'][w] / sx['it'].max(), color=GREY, lw=0.6)
for name, m in LOW:
    j = np.argmin(np.abs(sx['mz'] - m))
    if abs(sx['mz'][j] - m) <= m * TOL and sx['it'][j] >= MIN_LOW * sx['it'].max():
        i = 100 * sx['it'][j] / sx['it'].max(); e = (sx['mz'][j] - m) / m * 1e6
        bx.vlines(sx['mz'][j], 0, i, color=GREEN, lw=1.2)
        dx, y, ha = PLACE.get(name, (0, i + 3, 'center'))
        bx.text(sx['mz'][j] + dx, y, '%s\n%+.1f ppm' % (name, e), ha=ha, va='bottom', fontsize=6, color=GREEN, linespacing=1.0)
bx.set_xlim(90, 360); bx.set_ylim(0, 128)
bx.set_xlabel('$m/z$'); bx.set_ylabel('relative intensity (%)')
bx.spines['top'].set_visible(False); bx.spines['right'].set_visible(False)
bx.text(-0.2, 1.04, 'B', transform=bx.transAxes, fontsize=12, fontweight='bold')

cx = fig.add_subplot(gs[1, 1])
for key, mk in (('3b', 'o'), ('2a', 's')):
    sel = [x for x in series if x[0] == key]
    cx.scatter([100 * x[3] for x in sel], [x[4] for x in sel], marker=mk, s=24, facecolor='white' if key == '2a' else '0.3',
               edgecolor='0.2', linewidth=0.7, label='file %d' % (1 if key == '3b' else 2), zorder=3)
for idx, c in ((CLEAN[1], BLUE), (CONTAM[1], GREEN)):
    x = [x for x in series if x[0] == '3b' and x[1] == idx][0]
    cx.scatter(100 * x[3], x[4], s=70, facecolor='none', edgecolor=c, linewidth=1.2, zorder=4)
cx.set_xlabel('adenine or guanine (% of base peak)'); cx.set_ylabel('matched b/y ions')
cx.text(0.03, 0.04, 'Spearman $\\rho$ = %.2f' % rho, transform=cx.transAxes, fontsize=7)
cx.legend(fontsize=7, frameon=False, loc='upper right')
cx.set_xlim(-5, 105)
cx.spines['top'].set_visible(False); cx.spines['right'].set_visible(False)
cx.text(-0.22, 1.04, 'C', transform=cx.transAxes, fontsize=12, fontweight='bold')

plt.savefig('spectra_figure.pdf', bbox_inches='tight'); plt.savefig('spectra_figure.png', dpi=300, bbox_inches='tight')
print('figure: spectra_figure.pdf, spectra_figure.png')
