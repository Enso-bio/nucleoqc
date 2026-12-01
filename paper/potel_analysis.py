#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Analysis of the Potel et al. 2018 runs (PXD008289; potel_measure.py): nucleobase by protocol, identification
(MaxQuant/Andromeda, as deposited by the authors) by nucleobase band within each run, and how much of the protocol's
gain in identifications the within-run deficit explains. Writes table_s13.tsv. Runs offline.

The MS2 scan range of these Q Exactive HF runs starts at about precursor mass / 22 (lowest recorded peak), so m/z 136 is
always recorded only for precursor masses below ~2750 Da; 'restricted' metrics use those spectra only. The standard
E. coli runs start at m/z 160 and cannot be measured.
Usage: python potel_analysis.py"""
import collections
import numpy as np
import pandas as pd
from scipy import stats

A = [l.split('\t') for l in open('potel_runs.tsv', encoding='utf-8').read().split('\n') if l]
header = A[0]; A = [dict(zip(header, r)) for r in A[1:]]
prot = {a['run']: (a['organism'], a['protocol']) for a in A}
S = pd.read_csv('potel_spectra.tsv.gz', sep='\t')
E = {k: d[['pmz', 'z', 'nb', 'id']].to_numpy(float) for k, d in S.groupby('run')}     # pmz z nb id
MMAX = 2750
BANDS = [(0, 0.001, '<0.1 %'), (0.001, 0.02, '0.1-2 %'), (0.02, 0.10, '2-10 %'), (0.10, 0.30, '10-30 %'), (0.30, 1.01, '>=30 %')]
NAME = {'Std protocol': 'human, standard', 'Opt protocol': 'human, benzonase + precipitation', 'std': 'E. coli, standard',
        'std+prec': 'E. coli, precipitation only', 'opt': 'E. coli, benzonase + precipitation'}
ORDER = ['Std protocol', 'Opt protocol', 'std', 'std+prec', 'opt']


def usable(v):
    M = v[:, 0] * v[:, 1]
    return (v[:, 1] >= 1) & (M < MMAX)


print('1) Per run (nucleoqc metric on all MS2 and restricted to precursors < %d Da)' % MMAX)
print('   %-34s %-34s %6s %8s %6s %9s %9s %7s %8s' % ('protocol', 'run', 'cov136', 'verdict', 'nb10', 'nb10 res.', 'nb2 res.', 'type', 'ID MQ'))
res = collections.defaultdict(list); table = []
for p in ORDER:
    for a in sorted([a for a in A if a['protocol'] == p], key=lambda a: a['run']):
        v = E[a['run']]; u = usable(v)
        n10 = np.mean(v[u, 2] >= 0.10); n2 = np.mean(v[u, 2] >= 0.02)
        ok = float(a['coverage_136']) > 0.0
        res[p].append((float(a['nb10']), n10 if ok else np.nan, float(a['id_rate_maxquant'])))
        table.append(dict(organism={'Human': 'Homo sapiens', 'Ecoli': 'Escherichia coli'}[a['organism']],
                          protocol={'Std protocol': 'standard', 'Opt protocol': 'benzonase + precipitation', 'std': 'standard',
                                    'std+prec': 'precipitation only', 'opt': 'benzonase + precipitation'}[p],
                          run=a['run'], n_MS2_MaxQuant=a['n_ms2'], n_MS2_peak_lists=a['n_peak_list'], valid_nucleoqc=a['valid'],
                          reason=a['reason'], cov136=a['coverage_136'], hires=a['resolution_score'], ppm=a['ppm'], nb10=a['nb10'],
                          nb30=a['nb30'], nb2=a['nb2'], verdict_nucleoqc=a['verdict'], type=a['type'], rna_fragments=a['rna_fragments'],
                          dna_fragments=a['dna_fragments'], estimated_loss_nucleoqc=a['estimated_loss'], identified_MaxQuant=a['id_rate_maxquant'],
                          n_ms2_precursor_below_2750Da=int(u.sum()), nb10_restricted=n10 if ok else np.nan, nb2_restricted=n2 if ok else np.nan,
                          identified_MaxQuant_restricted=v[u, 3].mean()))
        print('   %-34s %-34s %6.2f %8s %5.1f%% %8s %8s %7s %7.1f%%'
              % (NAME[p], a['run'][:34], float(a['coverage_136']), a['verdict'][:8], 100 * float(a['nb10']),
                 ('%.1f%%' % (100 * n10)) if ok else '-', ('%.1f%%' % (100 * n2)) if ok else '-', a['type'], 100 * float(a['id_rate_maxquant'])))
pd.DataFrame(table).to_csv('table_s13.tsv', sep='\t', index=False, float_format='%.4f')
print('\n   Medians per protocol: restricted nb10 / identified by MaxQuant')
for p in ORDER:
    if res[p]:
        r = np.array(res[p])
        print('   %-34s n=%d  nb10 %s  ID %.1f %%' % (NAME[p], len(r), ('%.1f %%' % (100 * np.nanmedian(r[:, 1]))) if np.isfinite(r[:, 1]).any()
                                                     else 'not measurable', 100 * np.median(r[:, 2])))


def dose(runs, title):
    print('\n' + title)
    for lo, hi, name in BANDS:
        obs = exp_ = n = 0
        for k in runs:
            v = E[k][usable(E[k])]
            st = np.floor(v[:, 0] / 20); ctl = v[:, 2] < 0.001
            rate = {b: v[(st == b) & ctl, 3].mean() for b in np.unique(st) if ((st == b) & ctl).sum() >= 5}
            sel = (v[:, 2] >= lo) & (v[:, 2] < hi) & np.array([b in rate for b in st])
            if lo == 0:
                sel &= ctl
            obs += v[sel, 3].sum(); exp_ += sum(rate[b] for b in st[sel]); n += sel.sum()
        print('   nucleobase %-9s n=%7d  identified %5.1f %%  observed/expected %s'
              % (name, n, 100 * obs / max(n, 1), ('%.2f' % (obs / exp_)) if exp_ > 0 else '-'))


def within_run(runs, title):
    """within-run ratio for nucleobase >= 10 %: neighbours within +-10 Th with nucleobase < 10 %."""
    o_, e_ = [], []
    for k in runs:
        v = E[k][usable(E[k])]
        m = v[:, 2] >= 0.10
        if m.sum() < 20:
            continue
        ref = np.where(~m)[0]; oo = np.argsort(v[ref, 0]); ref, rp = ref[oo], v[ref, 0][oo]
        ex = []
        for i in np.where(m)[0]:
            a, b = np.searchsorted(rp, [v[i, 0] - 10, v[i, 0] + 10])
            if b - a >= 5:
                ex.append(v[ref[a:b], 3].mean())
        o_.append(v[m, 3].mean()); e_.append(np.mean(ex))
    o_, e_ = np.array(o_), np.array(e_)
    p = stats.wilcoxon(o_, e_).pvalue if len(o_) >= 5 else np.nan
    print('%s: %d runs; nucleobase >=10 %% identified %.1f %% vs expected %.1f %% (medians); median ratio %.2f; lower in %d of %d; Wilcoxon p = %.2g'
          % (title, len(o_), 100 * np.median(o_), 100 * np.median(e_), np.median(o_ / e_), (o_ < e_).sum(), len(o_), p))


measurable = [k for k in E if float(next(a for a in A if a['run'] == k)['coverage_136']) > 0]
dose(measurable, '2) Within-run dose-response, MaxQuant/Andromeda identifications (all measurable runs; strata run x 20 Th)')
for org in ('Human', 'Ecoli'):
    dose([k for k in measurable if prot[k][0] == org], '   %s only' % org)
print()
within_run(measurable, '3) Within-run ratio (all)')
for p in ORDER:
    ks = [k for k in measurable if prot[k][1] == p]
    if ks:
        within_run(ks, '   %s' % NAME[p])

print('\n4) Protocol comparison (Mann-Whitney, runs as units)')
for org, a, b in (('Human', 'Std protocol', 'Opt protocol'), ('Ecoli', 'std+prec', 'opt')):
    ra, rb = np.array(res[a]), np.array(res[b])
    print('   %s: restricted nb10 %s vs %s  p = %.3g; ID MaxQuant %.1f %% vs %.1f %%  p = %.3g'
          % (org, '/'.join('%.0f' % (100 * x) for x in ra[:, 1]), '/'.join('%.0f' % (100 * x) for x in rb[:, 1]),
             stats.mannwhitneyu(ra[:, 1], rb[:, 1]).pvalue, 100 * np.median(ra[:, 2]), 100 * np.median(rb[:, 2]),
             stats.mannwhitneyu(ra[:, 2], rb[:, 2]).pvalue))


def loss(k):
    """Equation 1 of the manuscript with MaxQuant identifications (spectra able to record m/z 136)."""
    v = E[k][usable(E[k])]; m = v[:, 2] >= 0.10
    ref = np.where(~m)[0]; oo = np.argsort(v[ref, 0]); ref, rp = ref[oo], v[ref, 0][oo]
    ex = []
    for i in np.where(m)[0]:
        a, b = np.searchsorted(rp, [v[i, 0] - 10, v[i, 0] + 10])
        if b - a >= 5:
            ex.append(v[ref[a:b], 3].mean())
    lost = m.sum() * (np.mean(ex) - v[m, 3].mean())
    return lost / (v[:, 3].sum() + lost)


def id_restricted(k):
    v = E[k][usable(E[k])]
    return v[:, 3].mean()


print('\n   Within-run loss (Equation 1, MaxQuant) against the gain between protocols. The loss is computed on spectra with')
print('   precursor mass < %d Da, so the identification rates are given on the same spectra (restricted) and, for reference,' % MMAX)
print('   on all MS2 spectra of the run (MaxQuant summary).')
for org, a, b in (('Human', 'Std protocol', 'Opt protocol'), ('Ecoli', 'std+prec', 'opt')):
    la = [loss(k) for k in measurable if prot[k][1] == a]; lb = [loss(k) for k in measurable if prot[k][1] == b]
    for label, ia, ib in (('restricted', np.median([id_restricted(k) for k in measurable if prot[k][1] == a]),
                           np.median([id_restricted(k) for k in measurable if prot[k][1] == b])),
                          ('all MS2', np.median(np.array(res[a])[:, 2]), np.median(np.array(res[b])[:, 2]))):
        print('   %s, %-10s: median loss %.1f %% (%s) and %.1f %% (%s); identified %.1f %% vs %.1f %% (%+.0f %% relative) '
              '-> the within-run loss corresponds to ~%.0f %% of the difference'
              % (org, label, 100 * np.median(la), a, 100 * np.median(lb), b, 100 * ia, 100 * ib, 100 * (ib / ia - 1),
                 100 * (np.median(la) - np.median(lb)) / (1 - ia / ib)))
