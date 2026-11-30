#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Analysis of low_band_spectra.tsv (low_band.py): spectrum features by nucleobase band, and the dose-response of
Figure 3 with controls restricted to spectra able to record a 0.1 % peak, and with strata of number of peaks or
base-peak intensity. Runs offline.
Usage: python low_band_analysis.py"""
import collections
import numpy as np

R = collections.defaultdict(list)
for l in open('low_band_spectra.tsv', encoding='utf-8').read().split('\n')[1:]:
    c = l.split('\t')
    if len(c) == 10:
        R[(c[0], c[1])].append([float(c[3]), float(c[4]), int(c[5]), float(c[6]), float(c[7]), int(c[8]), float(c[9])])
R = {k: np.array(v) for k, v in R.items()}   # pmz nb id base_peak tic n_peaks min_rel_intensity
print('%d contaminated files, %d spectra' % (len(R), sum(len(v) for v in R.values())))
BANDS = [(0, 0.001, '<0.1 %'), (0.001, 0.02, '0.1-2 %'), (0.02, 0.10, '2-10 %'), (0.10, 0.30, '10-30 %'), (0.30, 1.01, '>=30 %')]

print('\n1) Spectrum features by band (median of values relative to the median of their file)')
print('   band          n    base peak    TIC   n peaks   lowest recorded peak (% of base peak)   can record 0.1 %')
for lo, hi, name in BANDS:
    bp, tic, npk, mn, cap = [], [], [], [], []
    for v in R.values():
        s = (v[:, 1] >= lo) & (v[:, 1] < hi)
        bp += list(v[s, 3] / np.median(v[:, 3])); tic += list(v[s, 4] / np.median(v[:, 4]))
        npk += list(v[s, 5] / np.median(v[:, 5])); mn += list(v[s, 6]); cap += list(v[s, 6] <= 0.001)
    print('   %-9s %7d   %5.2f    %5.2f   %5.2f    %8.3f                               %5.1f %%'
          % (name, len(bp), np.median(bp), np.median(tic), np.median(npk), 100 * np.median(mn), 100 * np.mean(cap)))


def dose(control, extra=None, title=''):
    """observed/expected per band; expected = identification rate of controls in the same file x 20 Th (x extra stratum)."""
    print('\n' + title)
    for lo, hi, name in BANDS:
        obs = exp_ = n = 0
        for v in R.values():
            st = np.floor(v[:, 0] / 20) if extra is None else np.floor(v[:, 0] / 20) * 100 + extra(v)
            ctl = control(v)
            rate = {b: v[(st == b) & ctl, 2].mean() for b in np.unique(st) if ((st == b) & ctl).sum() >= 5}
            sel = (v[:, 1] >= lo) & (v[:, 1] < hi) & np.array([b in rate for b in st])
            if lo == 0:
                sel &= ctl
            obs += v[sel, 2].sum(); exp_ += sum(rate[b] for b in st[sel]); n += sel.sum()
        print('   nucleobase %-9s n=%6d  identified %5.1f %%  observed/expected %.2f' % (name, n, 100 * obs / max(n, 1), obs / max(exp_, 1e-9)))


def tercile_peaks(v):
    q = np.quantile(v[:, 5], [1 / 3, 2 / 3]); return np.digitize(v[:, 5], q)


def quintile_base_peak(v):
    q = np.quantile(v[:, 3], [0.2, 0.4, 0.6, 0.8]); return np.digitize(v[:, 3], q)


dose(lambda v: v[:, 1] < 0.001, title='2) As in Figure 3 (controls: nucleobase < 0.1 %)')
dose(lambda v: (v[:, 1] < 0.001) & (v[:, 6] <= 0.001),
     title='3) Controls restricted to spectra whose lowest recorded peak is <= 0.1 % of the base peak')
dose(lambda v: v[:, 1] < 0.001, extra=tercile_peaks, title='4) Strata file x 20 Th x tercile of number of peaks')
dose(lambda v: (v[:, 1] < 0.001) & (v[:, 6] <= 0.001), extra=tercile_peaks, title='5) Both adjustments (3 + 4)')
dose(lambda v: v[:, 1] < 0.001, extra=quintile_base_peak, title='6) Strata file x 20 Th x quintile of base-peak intensity')
