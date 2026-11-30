#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Rescoring with mokapot (Percolator algorithm) of the sharded Sage search, and loss in distinct peptides
(Methods: software rescue (5); Results: rescoring; Table S12). Runs offline.

Reads rescoring_psms.tsv.gz (rescoring_search.py). One linear model is trained on all files together (3-fold cross-
validation, mokapot 0.10) and q-values are computed per file from the cross-validated scores with the same estimator
as the hyperscore analysis (decoys / targets; mokapot's own (decoys + 1) / targets cannot reach 1 % with fewer than
100 targets). Two feature sets: standard Sage features, and the same without matched intensity (the only feature that
a nucleobase peak lowers directly).

Writes identifications_X.tsv / ids_spectra_X.tsv for X = hs (hyperscore, equals _1p up to tied scores), mk (mokapot),
mk2 (mokapot without matched intensity), read by identifications_analysis.py; rescoring_peptides.tsv; table_s12.tsv.
Usage: python rescoring_analysis.py ; then python identifications_analysis.py _mk   (and _hs, _mk2)"""
import numpy as np
import pandas as pd
for _a, _b in (('float_', np.float64), ('NaN', np.nan), ('Inf', np.inf)):   # aliases removed in NumPy 2, used by mokapot 0.10
    if not hasattr(np, _a):
        setattr(np, _a, _b)
import mokapot

D = pd.read_csv('rescoring_psms.tsv.gz', sep='\t', keep_default_na=False, dtype={'peptide': str, 'label': str})
for c in ['index', 'pmz', 'z', 'nb', 'id_hyperscore', 'phospho_enrichment']:
    D[c] = pd.to_numeric(D[c])
D['key'] = D['project'] + '|' + D['file']
print('%d files, %d spectra, %d with a PSM' % (D['key'].nunique(), len(D), (D['peptide'] != '').sum()))

P = D[D['peptide'] != ''].copy()
for c in ['hyperscore', 'delta_next', 'matched_peaks', 'longest_b', 'longest_y', 'longest_y_pct', 'missed_cleavages',
          'matched_intensity_pct', 'scored_candidates', 'poisson', 'isotope_error', 'precursor_ppm', 'fragment_ppm',
          'peptide_len', 'charge']:
    P[c] = pd.to_numeric(P[c])
P['ln_candidates'] = np.log(P['scored_candidates'].clip(lower=1))
# precursor error relative to the file's systematic offset (median of the 5 % best-scoring targets), as in recalibration
_off = {k: d[d['label'] == '1'].nlargest(max(10, len(d) // 20), 'hyperscore')['precursor_ppm'].median() for k, d in P.groupby('key')}
P['abs_ppm_prec'] = (P['precursor_ppm'] - P['key'].map(_off)).abs()
P['abs_ppm_frag'] = P['fragment_ppm'].abs()
for z in (2, 3, 4):
    P['z%d' % z] = (P['charge'] == z).astype(int)
P['target'] = P['label'] == '1'
FEATURES = ['hyperscore', 'delta_next', 'matched_peaks', 'longest_b', 'longest_y', 'longest_y_pct', 'missed_cleavages',
            'matched_intensity_pct', 'ln_candidates', 'poisson', 'isotope_error', 'abs_ppm_prec', 'abs_ppm_frag',
            'peptide_len', 'z2', 'z3', 'z4']


def mokapot_ids(feats, seed=1):
    ds = mokapot.LinearPsmDataset(P[['key', 'index', 'peptide', 'target'] + feats].copy(), target_column='target',
                                  spectrum_columns=['key', 'index'], peptide_column='peptide', group_column='key',
                                  feature_columns=feats, rng=seed)
    conf, models = mokapot.brew(ds, test_fdr=0.01, folds=3, rng=seed)
    ident, score = {}, {}
    for g, res in conf.group_confidence_estimates.items():
        d = res._data.sort_values(res._score_column, ascending=False)
        target = d[res._target_column].astype(bool).values
        t = np.cumsum(target); dd = np.cumsum(~target)
        q = np.minimum.accumulate((dd / np.maximum(t, 1))[::-1])[::-1]
        for k, i, s, qq, es in zip(d['key'], d['index'], d[res._score_column], q, target):
            score[(k, int(i))] = s
            if es and qq <= 0.01:
                ident[(k, int(i))] = 1
    if hasattr(getattr(models[0], 'estimator', None), 'coef_'):
        w = np.mean([m.estimator.coef_[0] for m in models], axis=0)
        print('   mean weights (standardised features): ' + ', '.join('%s %.2f' % (f, x) for f, x in sorted(zip(feats, w), key=lambda t: -abs(t[1]))))
    return ident, score


def write(suf, ident, score):
    """identifications_SUF.tsv and ids_spectra_SUF.tsv in the format of identifications.py."""
    with open('identifications_%s.tsv' % suf, 'w', encoding='utf-8') as fa, open('ids_spectra_%s.tsv' % suf, 'w', encoding='utf-8') as fb:
        fa.write('group\tproject\tfile\tphospho_enrichment\tlabelling\tn_ms2\tn_nucleobase_spectra\tid_rate_all\tid_rate_nucleobase\t'
                 'id_rate_no_nucleobase\tid_rate_expected_nucleobase\n')
        fb.write('project\tfile\tindex\tpmz\tz\tnb\tid\thyperscore\n')
        for k, d in D.groupby('key', sort=False):
            ide = np.array([ident.get((k, i), 0) for i in d['index']], bool)
            nb = d['nb'].values; pmz = d['pmz'].values; m = nb >= 0.10
            ref = np.where(~m)[0]; o = np.argsort(pmz[ref]); ref, rp = ref[o], pmz[ref][o]
            exp_ = []
            for i in np.where(m)[0]:
                a, b = np.searchsorted(rp, [pmz[i] - 10, pmz[i] + 10])
                if b - a >= 5:
                    exp_.append(ide[ref[a:b]].mean())
            r = d.iloc[0]
            fa.write('%s\t%s\t%s\t%d\t%s\t%d\t%d\t%.4f\t%s\t%.4f\t%s\n' % (
                r['group'], r['project'], r['file'], r['phospho_enrichment'], r['labelling'], len(d), m.sum(), ide.mean(),
                ('%.4f' % ide[m].mean()) if m.sum() else '', ide[~m].mean(), ('%.4f' % np.mean(exp_)) if exp_ else ''))
            for i, pz, z, n, e in zip(d['index'], pmz, d['z'], nb, ide):
                fb.write('%s\t%s\t%d\t%.4f\t%d\t%.3f\t%d\t%.2f\n' % (r['project'], r['file'], i, pz, z, n, e, score.get((k, i), 0.0)))


hs = {(k, i): 1 for k, i, e in zip(D['key'], D['index'], D['id_hyperscore']) if e}
write('hs', hs, {(k, i): float(h) for k, i, h in zip(P['key'], P['index'], P['hyperscore'])})
print('\nmokapot, all features')
mk, smk = mokapot_ids(FEATURES)
write('mk', mk, smk)
print('\nmokapot without matched intensity')
mk2, smk2 = mokapot_ids([f for f in FEATURES if f != 'matched_intensity_pct'])
write('mk2', mk2, smk2)

# ---- distinct peptides ------------------------------------------------------------------------------------------
pep = {(k, i): s for k, i, s in zip(P['key'], P['index'], P['peptide'])}
rows = []
for engine, suf, ident in (('hyperscore', 'hs', hs), ('mokapot', 'mk', mk)):
    # lost PSMs exactly as in the manuscript (Equation 1, identifications_analysis.py section 4): n_nb x (expected - observed)
    A = pd.read_csv('identifications_%s.tsv' % suf, sep='\t', keep_default_na=False,
                    dtype={'id_rate_nucleobase': str, 'id_rate_expected_nucleobase': str})
    A = A[(A['group'] == 'contaminated') & (A['id_rate_all'] >= 0.02) & (A['id_rate_expected_nucleobase'] != '')
          & (A['id_rate_nucleobase'] != '') & (A['n_nucleobase_spectra'] >= 20)]
    for _, a in A.iterrows():
        k = a['project'] + '|' + a['file']; d = D[D['key'] == k]
        ide = np.array([ident.get((k, i), 0) for i in d['index']], bool)
        m = d['nb'].values >= 0.10
        lost = a['n_nucleobase_spectra'] * (float(a['id_rate_expected_nucleobase']) - float(a['id_rate_nucleobase']))
        idx = d['index'].values
        counts = pd.Series([pep[(k, i)] for i in idx[ide]]).value_counts()
        N, U, n1 = int(counts.sum()), len(counts), int((counts == 1).sum())
        gt = n1 / max(N, 1)                          # Good-Turing: probability that one more PSM is a new peptide
        rows.append(dict(engine=engine, project=a['project'], file=a['file'], n=len(d), n_nb=int(m.sum()), psms=N, peptides=U,
                         singletons=n1, lost_psms=round(lost, 1), loss_psms=lost / (N + lost) if N + lost else 0, good_turing=gt,
                         lost_peptides=round(lost * gt, 1), loss_peptides=lost * gt / (U + lost * gt) if U + lost * gt else 0))
T = pd.DataFrame(rows)
T.to_csv('rescoring_peptides.tsv', sep='\t', index=False, float_format='%.4f')
print('\nLoss per contaminated file (Good-Turing: lost PSMs x singletons / PSMs)')
for engine, t in T.groupby('engine'):
    print('  %s: %d files; median loss %.1f %% of PSMs and %.1f %% of distinct peptides; median Good-Turing %.2f; '
          'peptide/PSM loss ratio (files with PSM loss > 5 %%) %.2f'
          % (engine, len(t), 100 * t['loss_psms'].median(), 100 * t['loss_peptides'].median(), t['good_turing'].median(),
             t[t['loss_psms'] > 0.05].eval('loss_peptides / loss_psms').median()))

# ---- Table S12 ----------------------------------------------------------------------------------------------------
k = ['group', 'project', 'file']
a = pd.read_csv('identifications_hs.tsv', sep='\t'); b = pd.read_csv('identifications_mk.tsv', sep='\t'); c = pd.read_csv('identifications_mk2.tsv', sep='\t')
S = a[k + ['phospho_enrichment', 'labelling', 'n_ms2', 'n_nucleobase_spectra', 'id_rate_all', 'id_rate_nucleobase', 'id_rate_expected_nucleobase']]
S.columns = k + ['phospho', 'label', 'n', 'n_nucleobase_10pct', 'id_total_hyperscore', 'id_nb_hyperscore', 'id_expected_nb_hyperscore']
S = S.merge(b[k + ['id_rate_all', 'id_rate_nucleobase', 'id_rate_expected_nucleobase']].set_axis(
    k + ['id_total_mokapot', 'id_nb_mokapot', 'id_expected_nb_mokapot'], axis=1), on=k)
S = S.merge(c[k + ['id_rate_nucleobase', 'id_rate_expected_nucleobase']].set_axis(
    k + ['id_nb_mokapot_no_intensity', 'id_expected_nb_mokapot_no_intensity'], axis=1), on=k)
for engine in ('hyperscore', 'mokapot'):
    q = T[T['engine'] == engine][['project', 'file', 'psms', 'peptides', 'loss_psms', 'loss_peptides', 'good_turing']]
    q.columns = ['project', 'file'] + ['%s_%s' % (x, engine) for x in ['PSMs', 'distinct_peptides', 'loss_PSMs', 'loss_distinct_peptides', 'good_turing']]
    S = S.merge(q, on=['project', 'file'], how='left')
S.to_csv('table_s12.tsv', sep='\t', index=False, float_format='%.4f')
print('\ntable_s12.tsv: %d files' % len(S))
