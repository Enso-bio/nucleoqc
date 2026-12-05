#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Table-of-contents graphic (3.25 x 1.75 in), drawn from the same real spectra as Figure 3 (spectra_figure.py).

Left: mirror plot of one phosphopeptide of PXD023674 identified without nucleobase (top) and with guanine as base
peak (bottom), same file and charge. Right: the main findings of the article. No generative AI is used.
Needs network access (about 12 MB from PRIDE), unless a cache made by an earlier run is given.
Usage: python toc_graphic.py [--cache spectra.npz]  -> toc_graphic.pdf, toc_graphic.png, toc_graphic.tif"""
import sys, os, json, re
import numpy as np

cache = sys.argv[sys.argv.index('--cache') + 1] if '--cache' in sys.argv else None
sys.argv = [sys.argv[0], 'sage', os.devnull]          # identifications.py reads SAGE and FASTA from argv at import
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

PROJECT, FILE = 'PXD023674', 'Katy_phospho_3b_R.raw.-1.mgf'
PEPTIDE = 'C[+57.02146]GSGPVHISGQHLVAVEEDAES[+79.96633]EDEEEEDVK'
CLEAN, CONTAM = 3780, 3579                            # as in spectra_figure.py
TOL = 20e-6
PROTON, H2O = 1.007276, 18.010565
AA = {'G': 57.02146, 'A': 71.03711, 'S': 87.03203, 'P': 97.05276, 'V': 99.06841, 'T': 101.04768, 'C': 103.00919,
      'L': 113.08406, 'I': 113.08406, 'N': 114.04293, 'D': 115.02694, 'Q': 128.05858, 'K': 128.09496, 'E': 129.04259,
      'M': 131.04049, 'H': 137.05891, 'F': 147.06841, 'R': 156.10111, 'Y': 163.06333, 'W': 186.07931}
BASES = {'A': 136.06177, 'G': 152.05669}


def load():
    if cache and os.path.exists(cache):
        z = np.load(cache)
        return [{'mz': z['%s_mz' % k], 'it': z['%s_it' % k], 'pmz': float(z['%s_pmz' % k])} for k in ('c', 'x')]
    import atlas
    import identifications as I
    if os.path.exists('pride_ftp_locations.json'):     # file locations as in rescoring_search.py
        urls = json.load(open('pride_ftp_locations.json', encoding='utf-8'))
        eligible = atlas.eligible_files
        atlas.eligible_files = lambda acc: ([(k.split('|', 1)[1], t, 'mgf' if k.lower().endswith('.mgf') else 'mzml', u)
                                             for k, (u, t) in urls.items() if k.startswith(acc + '|')] or eligible(acc))
    spectra = I.download(PROJECT, FILE)
    sc, sx = spectra[CLEAN], spectra[CONTAM]
    if cache:
        np.savez(cache, c_mz=sc['mz'], c_it=sc['it'], c_pmz=sc['pmz'], x_mz=sx['mz'], x_it=sx['it'], x_pmz=sx['pmz'])
    return [sc, sx]


def fragments(pep):
    r = np.array([AA[a] + (float(m) if m else 0.0) for a, m in re.findall(r'([A-Z])(?:\[([+-][0-9.]+)\])?', pep)])
    n = len(r)
    return {**{'b%d' % i: r[:i].sum() + PROTON for i in range(2, n)},
            **{'y%d' % i: r[n - i:].sum() + H2O + PROTON for i in range(2, n)}}


def annotate(s, frag):
    """Fragments matched within TOL among the 150 most intense peaks (Sage settings), as in spectra_figure.py."""
    keep = np.sort(np.argsort(s['it'])[-150:])
    mz, it = s['mz'][keep], s['it'][keep] / s['it'].max()
    hit = {}
    for name, m in frag.items():
        j = np.where(np.abs(mz - m) <= m * TOL)[0]
        if len(j):
            k = j[np.argmax(it[j])]; hit[name] = (mz[k], it[k])
    return hit


sc, sx = load()
frag = fragments(PEPTIDE)
hc, hx = annotate(sc, frag), annotate(sx, frag)
print('b/y ions matched: without nucleobase %d, with nucleobase %d' % (len(hc), len(hx)))
assert (len(hc), len(hx)) == (18, 14), 'not the spectra of Figure 3'

plt.rcParams.update({'font.family': 'Arial', 'font.size': 6, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'xtick.major.size': 2, 'pdf.fonttype': 42})
RED, BLUE, GREY, GREEN = '#c0504d', '#2f6fbf', '0.72', '#2e8b3a'
fig = plt.figure(figsize=(3.25, 1.75))

ax = fig.add_axes([0.035, 0.14, 0.53, 0.80])
for s, h, sign in ((sc, hc, 1), (sx, hx, -1)):
    rel = s['it'] / s['it'].max()
    ax.vlines(s['mz'], 0, sign * rel, color=GREY, lw=0.35)
    for name, (m, i) in h.items():
        ax.vlines(m, 0, sign * i, color=BLUE if name[0] == 'b' else RED, lw=0.7)
for name, m in BASES.items():
    j = np.argmin(np.abs(sx['mz'] - m))
    assert abs(sx['mz'][j] - m) <= m * TOL
    ax.vlines(sx['mz'][j], 0, -sx['it'][j] / sx['it'].max(), color=GREEN, lw=1.3)
ax.text(170, -0.93, 'adenine\nguanine', color=GREEN, fontsize=5.5, fontweight='bold', va='center', linespacing=0.95)
ax.axhline(0, color='k', lw=0.5)
ax.set_xlim(90, 1550); ax.set_ylim(-1.08, 1.08)
ax.set_yticks([]); ax.set_xticks([200, 600, 1000, 1400])
ax.tick_params(labelsize=5, pad=1)
ax.set_xlabel('$m/z$', fontsize=5.5, labelpad=0.5)
for sp in ('top', 'right', 'left'):
    ax.spines[sp].set_visible(False)
ax.text(1540, 0.98, 'clean spectrum\n18 b/y ions', ha='right', va='top', fontsize=5.5, linespacing=1.0)
ax.text(1540, -0.98, 'with nucleobases\n14 b/y ions', ha='right', va='bottom', fontsize=5.5, linespacing=1.0)
ax.text(1490, 0.47, 'b', color=BLUE, ha='right', fontsize=5.5, fontweight='bold')
ax.text(1540, 0.47, 'y', color=RED, ha='right', fontsize=5.5, fontweight='bold')
ax.text(-0.005, 0.5, 'same peptide, same run', transform=ax.transAxes, rotation=90, ha='right', va='center',
        fontsize=5, color='0.35')

fig.patches.append(FancyArrowPatch((0.585, 0.55), (0.645, 0.55), transform=fig.transFigure,
                                   arrowstyle='-|>', mutation_scale=7, lw=0.8, color='0.3'))
fig.text(0.815, 0.87, '1 in 12', ha='center', va='center', fontsize=13, fontweight='bold', color=GREEN)
fig.text(0.815, 0.745, 'evaluable PRIDE projects\ncarry co-isolated nucleic acid', ha='center', va='center',
         fontsize=5.5, linespacing=1.05)
fig.text(0.815, 0.545, 'fewer peptide identifications\nin affected spectra', ha='center', va='center',
         fontsize=5.5, linespacing=1.05)
fig.patches.append(FancyBboxPatch((0.675, 0.09), 0.28, 0.25, transform=fig.transFigure, boxstyle='round,pad=0.01',
                                  facecolor='#eef3fa', edgecolor=BLUE, lw=0.6))
fig.text(0.815, 0.265, 'nucleoqc', ha='center', va='center', fontsize=8, fontweight='bold', family='Consolas', color=BLUE)
fig.text(0.815, 0.155, 'flags it from MS2 spectra,\nno database search', ha='center', va='center', fontsize=5,
         linespacing=1.05)

for ext, kw in (('pdf', {}), ('png', {'dpi': 600}), ('tif', {'dpi': 600, 'pil_kwargs': {'compression': 'tiff_lzw'}})):
    fig.savefig('toc_graphic.' + ext, **kw)
print('figure: toc_graphic.pdf, toc_graphic.png, toc_graphic.tif')
