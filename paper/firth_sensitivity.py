#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Sensitivity analysis of the multivariable model of Figure 2 (protocol features vs contamination, nb10 > 1 %).
The main model (protocol_annotation.py) is a logistic regression with a mild L2 penalty (lambda = 0.5, intercept not
penalised) and Wald intervals. With 32 contaminated projects and 14 predictors (about 2.3 events per predictor), this
script refits the same design with Firth's penalised likelihood (Jeffreys prior), with profile penalised-likelihood
95 % intervals and penalised likelihood-ratio p values (Heinze & Schemper 2002). Runs offline.
Usage: python firth_sensitivity.py  -> firth_sensitivity_results.txt"""
import io
import math
import runpy
import contextlib
import numpy as np
from scipy import optimize, stats

with contextlib.redirect_stdout(io.StringIO()):          # rebuild the exact design of protocol_annotation.py
    import sys
    sys.argv = ['protocol_annotation.py', 'analyse']
    G = runpy.run_path('protocol_annotation.py', run_name='__main__')
P, VARS, X0, logistic = G['P'], G['VARS'], G['X'], G['logistic']
names = VARS + ['year >= 2018']
y = np.array([r['nb'] > 0.01 for r in P], float)
X = np.column_stack([np.ones(len(y)), X0])


def pen_loglik(b, X=X):
    eta = X @ b; p = 1 / (1 + np.exp(-eta)); w = p * (1 - p)
    sign, logdet = np.linalg.slogdet(X.T @ (X * w[:, None]))
    return (y * eta - np.logaddexp(0, eta)).sum() + 0.5 * logdet


def firth(X, offset=None, start=None, it=200):
    """Firth logistic regression by modified-score Newton iterations with step halving."""
    off = np.zeros(len(y)) if offset is None else offset
    b = np.zeros(X.shape[1]) if start is None else start.copy()

    def ll(b):
        eta = X @ b + off; p = 1 / (1 + np.exp(-eta)); w = p * (1 - p)
        return (y * eta - np.logaddexp(0, eta)).sum() + 0.5 * np.linalg.slogdet(X.T @ (X * w[:, None]))[1]
    cur = ll(b)
    for _ in range(it):
        eta = X @ b + off; p = 1 / (1 + np.exp(-eta)); w = p * (1 - p)
        I = X.T @ (X * w[:, None]); Ii = np.linalg.inv(I)
        h = np.einsum('ij,jk,ik->i', X * np.sqrt(w)[:, None], Ii, X * np.sqrt(w)[:, None])
        step = Ii @ (X.T @ (y - p + h * (0.5 - p)))
        t = 1.0
        while t > 1e-6:
            nb = b + t * step; new = ll(nb)
            if new >= cur - 1e-10:
                break
            t /= 2
        b, prev, cur = nb, cur, new
        if np.max(np.abs(t * step)) < 1e-8:
            break
    return b, cur


bhat, lmax = firth(X)
crit = stats.chi2.ppf(0.95, 1) / 2


def profile(j, v):
    """maximum penalised log-likelihood with coefficient j fixed at v (the Jeffreys term uses the full design)."""
    keep = [k for k in range(X.shape[1]) if k != j]

    def neg(bk):
        b = np.empty(X.shape[1]); b[keep] = bk; b[j] = v
        return -pen_loglik(b)
    r = optimize.minimize(neg, bhat[keep], method='BFGS')
    return -r.fun


lines = []
out = lambda s='': (print(s, flush=True), lines.append(s))
b2, se2, p2 = logistic(X0, y)
out('Figure 2 model: %d projects without nucleic acid by design, %d contaminated (nb10 > 1 %%), %d predictors '
    '(%.1f events per predictor)' % (len(y), int(y.sum()), len(names), y.sum() / len(names)))
out('%-22s %-34s %-34s' % ('', 'L2-penalised (main, Wald)', 'Firth (profile likelihood)'))
for j, n in enumerate(names, start=1):
    lo = optimize.brentq(lambda v: lmax - profile(j, v) - crit, bhat[j] - 15, bhat[j])
    hi = optimize.brentq(lambda v: profile(j, v) - lmax + crit, bhat[j], bhat[j] + 15)
    pv = stats.chi2.sf(2 * (lmax - profile(j, 0.0)), 1)
    out('%-22s OR %5.2f (%.2f-%.2f) p %.3f     OR %5.2f (%.3g-%.3g) p %.3f'
        % (n, math.exp(b2[j - 1]), math.exp(b2[j - 1] - 1.96 * se2[j - 1]), math.exp(b2[j - 1] + 1.96 * se2[j - 1]), p2[j - 1],
           math.exp(bhat[j]), math.exp(lo), math.exp(hi), pv))
open('firth_sensitivity_results.txt', 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
