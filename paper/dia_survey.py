#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""nb10 in data-independent acquisition (DIA/SWATH) files deposited in PRIDE.

Candidate projects come from PRIDE keyword searches (DIA, SWATH, diaPASEF, DIA-NN, Spectronaut...), restricted to
high-resolution instruments and to projects with uncompressed MGF or mzML files. Up to three files per project are
read in three 4 MB chunks (as in the atlas) and measured with nucleoqc.metrics.measure, unchanged.
Each file is classified as DIA or DDA from its own spectra:
  mzML: median isolation width (MS:1000828 + MS:1000829) >= 4 Th -> DIA
  both: <= 5 % distinct precursor m/z values (rounded to 0.01) among >= 200 MS2 spectra -> DIA (repeating windows)
Random-match control: the same metric at adenine and guanine + 0.37 Th (no common ion there), because DIA spectra
are much denser than DDA spectra.
Usage: python dia_survey.py [target_projects]   -> dia_survey.tsv (resumable)"""
import sys, os, re, json, gzip, random, collections, urllib.parse
import numpy as np

TARGET = int(sys.argv[1]) if len(sys.argv) > 1 else 150
sys.argv = [sys.argv[0]]
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from nucleoqc import pride, reading, metrics
import atlas                                           # FLAGS (protocol features) and INSTR, as in the atlas

OUTPUT = 'dia_survey.tsv'
CANDIDATES = 'dia_candidates.json.gz'                 # PRIDE search results change over time; this is the set used
CANDIDATE_FIELDS = ('accession', 'title', 'projectDescription', 'sampleProcessingProtocol', 'keywords', 'instruments',
                    'submissionDate', 'experimentTypes')
WORKERS = 5
KEYWORDS = ['data-independent acquisition', 'DIA', 'SWATH', 'SWATH-MS', 'diaPASEF', 'DIA-NN', 'Spectronaut',
            'OpenSWATH', 'data independent', 'DIA phosphoproteomics', 'phosphoproteomics DIA', 'Astral DIA']
PAGES = 6
NULL_SHIFT = 0.37
RNG = random.Random(20261205)
_RE_SPEC = re.compile(r'<spectrum\b.*?</spectrum>', re.S)
_RE_LEVEL = re.compile(r'accession="MS:1000511"[^>]*value="(\d+)"')
_RE_LO = re.compile(r'accession="MS:1000828"[^>]*value="([0-9.eE+-]+)"')
_RE_HI = re.compile(r'accession="MS:1000829"[^>]*value="([0-9.eE+-]+)"')
COLS = ['project', 'year', 'instrument', 'experiment_type', 'phospho_enrichment', 'nuclease', 'title', 'file', 'format',
        'file_MB', 'acquisition', 'isolation_width', 'distinct_pmz', 'n_ms2', 'valid', 'reason', 'cov136', 'hires',
        'nb10', 'nb2', 'A2', 'G2', 'C2', 'U2', 'ribose2', 'null_nb10', 'null_nb2', 'type', 'rna_fragments',
        'dna_fragments', 'median_peaks']


def isolation_widths(chunks):
    w = []
    for t in chunks:
        for blk in _RE_SPEC.findall(t.decode('latin-1')):
            lv = _RE_LEVEL.search(blk)
            lo, hi = _RE_LO.search(blk), _RE_HI.search(blk)
            if lv and lv.group(1) == '2' and lo and hi:
                w.append(float(lo.group(1)) + float(hi.group(1)))
    return float(np.median(w)) if w else float('nan')


def null_rate(spectra, thr):
    a = np.array([metrics.rel(s, metrics.ADENINE + NULL_SHIFT) for s in spectra])
    g = np.array([metrics.rel(s, metrics.GUANINE + NULL_SHIFT) for s in spectra])
    return float(np.mean(np.maximum(a, g) >= thr))


def measure_file(name, size, fmt, url):
    row = {'file': name, 'format': fmt, 'file_MB': round(size / 1e6)}
    try:
        chunks = pride.read_remote(url, size)
        spectra = reading.parse(chunks, fmt)
    except reading.NumpressError:
        row.update(valid=False, reason='numpress', n_ms2=0); return row
    except Exception as e:
        row.update(valid=False, reason='download/parse error: %s' % str(e)[:60], n_ms2=0); return row
    width = isolation_widths(chunks) if fmt == 'mzml' else float('nan')
    pm = np.round([s['pmz'] for s in spectra], 2)
    distinct = len(set(pm)) / len(pm) if len(pm) else float('nan')
    dia = (width >= 4) if width == width else (len(pm) >= 200 and distinct <= 0.05)
    row.update(acquisition='DIA' if dia else 'DDA', isolation_width=width, distinct_pmz=distinct,
               median_peaks=int(np.median([len(s['mz']) for s in spectra])) if spectra else 0)
    r = metrics.measure(spectra)
    row.update(n_ms2=r['n'], valid=r['valid'], reason=r.get('reason', ''))
    for k in ('cov136', 'hires', 'nb10', 'nb2', 'A2', 'G2', 'C2', 'U2', 'ribose2', 'type', 'rna_fragments', 'dna_fragments'):
        if k in r:
            row[k] = r[k]
    if r['n'] >= metrics.MIN_SPECTRA:
        row['null_nb10'], row['null_nb2'] = null_rate(spectra, 0.10), null_rate(spectra, 0.02)
    return row


def candidates():
    seen, out = set(), []
    for kw in KEYWORDS:
        for page in range(PAGES):
            try:
                ps = pride._get_json(pride.API + 'search/projects?keyword=%s&pageSize=100&page=%d'
                                     % (urllib.parse.quote(kw), page))
            except ConnectionError:
                break
            if not ps:
                break
            for p in ps:
                acc = p.get('accession')
                if acc and acc not in seen:
                    seen.add(acc); out.append(p)
    RNG.shuffle(out)
    return out


def fmt_val(v):
    if isinstance(v, float):
        return '' if v != v else '%.4f' % v
    return str(v).replace('\t', ' ').replace('\n', ' ')


def project_rows(p):
    acc = p['accession']
    ins = atlas.as_text(p.get('instruments'))
    if not re.search(atlas.INSTR, ins, re.I):
        return None
    try:
        fs = [f for f in pride.files(acc) if 1.5e7 < f[1] < 1.2e10]
    except Exception:
        return None
    if not fs:
        return None
    r2 = random.Random(acc)
    dia_named = [f for f in fs if re.search(r'dia|swath', f[0], re.I) and not re.search(r'librar|dda', f[0], re.I)]
    pick = r2.sample(dia_named, min(2, len(dia_named))) if dia_named else []
    rest = [f for f in fs if f not in pick]
    pick += r2.sample(rest, min(3 - len(pick), len(rest)))
    txt = ' '.join(str(p.get(k, '')) for k in ('title', 'projectDescription', 'sampleProcessingProtocol', 'keywords')).lower()
    meta = {'project': acc, 'year': str(p.get('submissionDate', ''))[:4], 'instrument': ins[:60],
            'experiment_type': atlas.as_text(p.get('experimentTypes'))[:60],
            'phospho_enrichment': int(bool(re.search(atlas.FLAGS['phospho_enrichment'], txt))),
            'nuclease': int(bool(re.search(atlas.FLAGS['nuclease'], txt))),
            'title': ' '.join(str(p.get('title', '')).split())[:80]}
    return [{**meta, **measure_file(*f)} for f in pick]


if __name__ == '__main__':
    import threading
    from concurrent.futures import ThreadPoolExecutor
    done_projects = set()
    if os.path.exists(OUTPUT):
        done_projects = {l.split('\t')[0] for l in open(OUTPUT, encoding='utf-8').read().splitlines()[1:]}
    else:
        open(OUTPUT, 'w', encoding='utf-8').write('\t'.join(COLS) + '\n')
    if os.path.exists(CANDIDATES):                    # the keyword searches are slow; reuse them
        ps = json.load(gzip.open(CANDIDATES, 'rt', encoding='utf-8'))
    else:                                             # keep only the fields used here, in the shuffled order
        ps = [{k: p[k] for k in CANDIDATE_FIELDS if k in p} for p in candidates()]
        json.dump(ps, gzip.open(CANDIDATES, 'wt', encoding='utf-8'))
    print('%d candidate projects from the keyword searches' % len(ps), flush=True)
    lock, state = threading.Lock(), {'n': len(done_projects)}

    def work(p):
        if state['n'] >= TARGET:
            return
        rows = project_rows(p)
        if not rows:
            return
        with lock:
            if state['n'] >= TARGET:
                return
            state['n'] += 1
            with open(OUTPUT, 'a', encoding='utf-8') as fh:
                for row in rows:
                    fh.write('\t'.join(fmt_val(row.get(c, '')) for c in COLS) + '\n')
                    print('%3d %s %-4s %-5s %-38s valid=%s nb10=%s %s' % (state['n'], row['project'], row.get('acquisition', '?'),
                          row['format'], row['file'][:38], row.get('valid'), fmt_val(row.get('nb10', '')), row.get('reason', '')), flush=True)

    with ThreadPoolExecutor(WORKERS) as ex:
        list(ex.map(work, [p for p in ps if p['accession'] not in done_projects]))
