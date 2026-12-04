#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Bland-Altman analysis of the independent validation of nucleoqc (same 33 files as nucleoqc_calibration.py):
difference (measured - estimated loss) against the mean of the two, with bias and 95 % limits of agreement, and mean
absolute error and RMSE separately for contaminated and clean files. Runs offline.
Usage: python bland_altman.py  -> bland_altman_figure.png, bland_altman_results.txt"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

tab = lambda f: (lambda L: [dict(zip(L[0], r)) for r in L[1:] if len(r) == len(L[0])])(
    [l.split('\t') for l in open(f, encoding='utf-8').read().split('\n') if l])
F = [dict(r, group='contaminated') for r in tab('validation_independent.tsv')] + tab('validation_extended.tsv')
F = [r for r in F if float(r['id_rate_all']) >= 0.02]                 # valid searches, as in nucleoqc_calibration.py
e = np.array([100 * float(r['estimated_loss']) for r in F]); m = np.array([100 * float(r['measured_loss']) for r in F])
g = np.array([r['group'] for r in F])
d = m - e; a = (m + e) / 2
bias, sd = d.mean(), d.std(ddof=1); lo, hi = bias - 1.96 * sd, bias + 1.96 * sd

lines = []
out = lambda s='': (print(s, flush=True), lines.append(s))
out('Bland-Altman, %d independent files (%d contaminated, %d clean); loss in percentage points' % (len(F), (g == 'contaminated').sum(), (g == 'clean').sum()))
out('   bias (measured - estimated) %+.2f; SD %.2f; 95 %% limits of agreement %+.2f to %+.2f' % (bias, sd, lo, hi))
out('   outside the limits: %s' % ', '.join('%s (estimated %.1f, measured %.1f)' % (F[i]['project'], e[i], m[i]) for i in np.where((d < lo) | (d > hi))[0]))
for grp in ('contaminated', 'clean'):
    s = g == grp
    out('   %-12s n = %2d  mean absolute error %.2f  median absolute error %.2f  RMSE %.2f  bias %+.2f'
        % (grp, s.sum(), np.abs(d[s]).mean(), np.median(np.abs(d[s])), np.sqrt((d[s] ** 2).mean()), d[s].mean()))
small = a < 10
out('   mean loss < 10 points: n = %d, mean absolute error %.2f; >= 10 points: n = %d, mean absolute error %.2f'
    % (small.sum(), np.abs(d[small]).mean(), (~small).sum(), np.abs(d[~small]).mean()))
open('bland_altman_results.txt', 'w', encoding='utf-8').write('\n'.join(lines) + '\n')

fig, ax = plt.subplots(figsize=(5.2, 3.6))
for grp, c, lab in (('contaminated', '#c0504d', 'contaminated'), ('clean', '#2f6fbf', 'clean control')):
    s = g == grp
    ax.scatter(a[s], d[s], s=22, c=c, label='%s (n = %d)' % (lab, s.sum()), edgecolor='white', linewidth=0.4, zorder=3)
for y, ls in ((bias, '-'), (lo, '--'), (hi, '--')):
    ax.axhline(y, color='0.35', lw=0.8, ls=ls)
ax.axhline(0, color='0.75', lw=0.6, zorder=0)
x1 = a.max() * 1.02
ax.text(x1, bias, ' bias %+.1f' % bias, va='bottom', ha='right', fontsize=7)
ax.text(x1, hi, ' +1.96 SD %+.1f' % hi, va='bottom', ha='right', fontsize=7)
ax.text(x1, lo, ' -1.96 SD %+.1f' % lo, va='top', ha='right', fontsize=7)
ax.set_xlabel('mean of estimated and measured loss (% of identifications)')
ax.set_ylabel('measured - estimated (points)')
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.legend(fontsize=7, frameon=False, loc='upper left')
plt.tight_layout(); plt.savefig('bland_altman_figure.png', dpi=300)
print('figure: bland_altman_figure.png')
