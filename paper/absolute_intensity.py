#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Absolute vs relative nucleobase intensity (Results: dose-response; Discussion: mechanism).

The metric is relative to the base peak, so a weak peptide makes a fixed nucleobase look larger. Using
low_band_spectra.tsv (same chunks and Sage identifications as Figure 3) the nucleobase signal is split into an
absolute part, N = nb x base peak (adenine or guanine, whichever is larger), and a peptide part, P = TIC - N.
 1) dose-response with strata file x 20 Th x within-file quintile of P (peptide signal held fixed), bands of relative nb;
 2) the same with bands of absolute N (relative to the file's median base peak);
 3) logistic regression with file fixed effects: identified ~ log N + log P (+ precursor m/z), and relative nb with log P.
Runs offline.  Usage: python absolute_intensity.py"""
import collections
import numpy as np
import statsmodels.api as sm

R = collections.defaultdict(list)
for l in open('low_band_spectra.tsv', encoding='utf-8').read().split('\n')[1:]:
    c = l.split('\t')
    if len(c) == 10:
        R[(c[0], c[1])].append([float(c[3]), float(c[4]), int(c[5]), float(c[6]), float(c[7])])
R = {k: np.array(v) for k, v in R.items()}           # pmz nb id base_peak tic
for k, v in R.items():
    N = v[:, 1] * v[:, 3]; P = np.maximum(v[:, 4] - N, 1.0)
    R[k] = np.column_stack([v, N / np.median(v[:, 3]), P])   # 5: N relative to the file's median base peak, 6: P
BANDS = [(0, 0.001, '<0.1 %'), (0.001, 0.02, '0.1-2 %'), (0.02, 0.10, '2-10 %'), (0.10, 0.30, '10-30 %'), (0.30, 1e9, '>=30 %')]
print('%d files, %d spectra' % (len(R), sum(len(v) for v in R.values())))


def quintile(x):
    return np.digitize(x, np.quantile(x, [0.2, 0.4, 0.6, 0.8]))


def dose(col, title, extra=None):
    print('\n' + title)
    for lo, hi, name in BANDS:
        obs = exp_ = n = 0
        for v in R.values():
            st = np.floor(v[:, 0] / 20) * 10 + (extra(v) if extra else 0)
            ctl = v[:, 1] < 0.001                      # controls: relative nucleobase < 0.1 % in every analysis
            rate = {b: v[(st == b) & ctl, 2].mean() for b in np.unique(st) if ((st == b) & ctl).sum() >= 5}
            sel = (v[:, col] >= lo) & (v[:, col] < hi) & np.array([b in rate for b in st])
            sel = sel & ctl if lo == 0 else sel & ~ctl
            obs += v[sel, 2].sum(); exp_ += sum(rate[b] for b in st[sel]); n += sel.sum()
        print('   %-9s n=%6d  identified %5.1f %%  observed/expected %.2f' % (name, n, 100 * obs / max(n, 1), obs / max(exp_, 1e-9)))


dose(1, '1a) As Figure 3 (bands of relative nucleobase; strata file x 20 Th)')
dose(1, '1b) Bands of relative nucleobase, strata file x 20 Th x quintile of peptide signal P = TIC - N',
     extra=lambda v: quintile(np.log(v[:, 6])))
dose(5, '2a) Bands of ABSOLUTE nucleobase (N / median base peak of the file); strata file x 20 Th')
dose(5, '2b) Bands of ABSOLUTE nucleobase, strata file x 20 Th x quintile of P',
     extra=lambda v: quintile(np.log(v[:, 6])))

print('\n3) Per-spectrum logistic regression, file fixed effects (+ precursor m/z and m/z^2). Odds ratios per log10 unit.')
X, y, F = [], [], []
keys = sorted(R)
for j, k in enumerate(keys):
    v = R[k]
    X.append(np.column_stack([np.log10(v[:, 5] + 1e-3), np.log10(v[:, 6] / np.median(v[:, 6])), v[:, 0] / 1000, (v[:, 0] / 1000) ** 2,
                              v[:, 1]]))
    y.append(v[:, 2]); F.append(np.full(len(v), j))
X = np.vstack(X); y = np.concatenate(y); F = np.concatenate(F)
D = np.zeros((len(F), len(keys) - 1))
for j in range(1, len(keys)):
    D[F == j, j - 1] = 1
D = np.column_stack([np.ones(len(F)), D])
for name, cols, labels in (('absolute nucleobase only', [0, 2, 3], ['log10 N']),
                           ('peptide signal only', [1, 2, 3], ['log10 P']),
                           ('both', [0, 1, 2, 3], ['log10 N', 'log10 P']),
                           ('relative nucleobase (nb, 0-1) and P', [4, 1, 2, 3], ['relative nb', 'log10 P'])):
    r = sm.Logit(y, np.column_stack([X[:, cols], D])).fit(disp=0, maxiter=300)
    ci = r.conf_int()
    print('   %-36s ' % name + '; '.join('%s OR %.2f (%.2f-%.2f)' % (e, np.exp(r.params[i]), np.exp(ci[i, 0]), np.exp(ci[i, 1]))
                                         for i, e in enumerate(labels)) + '   [AIC %.0f]' % r.aic)

print('\n4) Spectra with nucleobase >= 30 %%: median P relative to the file median %.2f; controls %.2f'
      % (np.median(np.concatenate([v[v[:, 1] >= 0.3, 6] / np.median(v[:, 6]) for v in R.values()])),
         np.median(np.concatenate([v[v[:, 1] < 0.001, 6] / np.median(v[:, 6]) for v in R.values()]))))
print('   Spectra with nucleobase >= 30 %%: median N relative to the median base peak of the file %.2f'
      % np.median(np.concatenate([v[v[:, 1] >= 0.3, 5] for v in R.values()])))
