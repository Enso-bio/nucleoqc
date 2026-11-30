#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""RNA/DNA call of nucleoqc checked against PRIDE projects whose nucleic acid is known by design (Table S11).

Steps (run in order):
  python type_validation.py search    PRIDE keyword search -> type_validation_candidates.json (reviewed by hand)
  python type_validation.py plan      up to six files per curated project -> type_validation_plan.json
  python type_validation.py measure   nucleoqc on three 4 MB chunks per file -> type_validation.tsv
  python type_validation.py analyse   confusion table (printed) and table_s11.tsv
The curated project lists below are the result of the manual review of the keyword search."""
import sys, os, csv, re, json, time, urllib.request, urllib.parse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from nucleoqc import pride, reading, metrics

API = 'https://www.ebi.ac.uk/pride/ws/archive/v3/'
KEYWORDS = {
    'RNA': ['RNA interactome capture', 'protein-RNA crosslinking', 'RNA-protein crosslinking', 'RNA binding proteome', 'RBPome',
            'XRNAX', 'orthogonal organic phase separation', 'RNA pull-down', 'ribosome purification', 'purified ribosomes',
            'polysome proteomics', 'ribonucleoprotein purification', 'spliceosome purification', 'CLIP mass spectrometry',
            'RNA affinity purification'],
    'DNA': ['nucleosome purification', 'purified nucleosomes', 'chromatin purification', 'DNA pull-down', 'DNA affinity purification',
            'protein-DNA crosslinking', 'iPOND', 'nascent DNA', 'PICh', 'chromatin immunoprecipitation mass spectrometry', 'ChIP-MS',
            'RIME', 'telomere proteomics', 'plasmid DNA pulldown', 'biotinylated DNA']}
CURATED = {   # class -> projects kept after reading title and protocol of every candidate
    'RNA': 'PXD032939 PXD023976 PXD023878 PXD039054 PXD010520 PXD041240 PXD073280 PXD047963 PXD026586 PXD026386 PXD024527 '
           'PXD018578 PXD014933 PXD046239 PXD019270 PXD054183 PXD053619 PXD043301',
    'DNA': 'PXD063373 PXD054553 PXD054584 PXD014898 PXD061281 PXD055129 PXD050381 PXD025339 PXD031869 PXD029688 PXD021335 '
           'PXD016385 PXD006662 PXD018600',
    'chromatin': 'PXD053040 PXD041472 PXD012818 PXD026101 PXD047767 PXD047582 PXD013349',
    'nucleotide': 'PXD067389 PXD044412 PXD038387 PXD034348',
    'RNA+DNA': 'PXD048145'}
COLS = ['class', 'project', 'file', 'verdict', 'n', 'valid', 'reason', 'nb10', 'nb30', 'nb2', 'A2', 'G2', 'C2', 'ribose2',
        'coverage_136', 'resolution_score', 'ppm', 'type', 'rna_fragments', 'dna_fragments']


def get(u):
    return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'nucleoqc'}), timeout=60))


def project_files(acc):
    os.makedirs('type_validation_files', exist_ok=True)
    p = 'type_validation_files/%s.json' % acc
    if os.path.exists(p):
        return json.load(open(p))
    for k in range(3):
        try:
            f = pride.files(acc); json.dump(f, open(p, 'w')); return f
        except Exception:
            time.sleep(5)
    return None


def search():
    res = {}
    for g, ks in KEYWORDS.items():
        for k in ks:
            for page in range(2):
                try:
                    d = get(API + 'search/projects?keyword=%s&pageSize=100&page=%d' % (urllib.parse.quote(k), page))
                except Exception as e:
                    print('error', k, e); continue
                if not d:
                    break
                for x in d:
                    a = x['accession']; res.setdefault(a, {'acc': a, 'title': x.get('title', ''), 'groups': set(), 'keywords': set()})
                    res[a]['groups'].add(g); res[a]['keywords'].add(k)
            time.sleep(0.5)
    with ThreadPoolExecutor(6) as ex:
        F = dict(zip(res, ex.map(project_files, list(res))))
    out = [dict(acc=a, title=r['title'], groups=sorted(r['groups']), keywords=sorted(r['keywords']), n_files=len(F[a]))
           for a, r in res.items() if F.get(a)]
    json.dump(out, open('type_validation_candidates.json', 'w', encoding='utf-8'), indent=0, ensure_ascii=False)
    print('%d projects found, %d with readable MGF/mzML files' % (len(res), len(out)))


def plan():
    out = []
    for g, s in CURATED.items():
        for a in s.split():
            f = project_files(a) or []
            f = [x for x in f if x[1] > 2_000_000] or f
            k = min(6, len(f)); idx = sorted({round(i * (len(f) - 1) / max(k - 1, 1)) for i in range(k)}) if f else []
            out += [[g, a] + list(f[i]) for i in idx]
            print(g, a, len(f), '->', len(idx))
    json.dump(out, open('type_validation_plan.json', 'w'), indent=0)
    print(len(out), 'files')


def measure():
    jobs = json.load(open('type_validation_plan.json')); out = 'type_validation.tsv'
    done = set()
    if os.path.exists(out):
        done = {(r['project'], r['file']) for r in csv.DictReader(open(out, encoding='utf-8'), delimiter='\t')}
    w = open(out, 'a', newline='', encoding='utf-8'); wr = csv.DictWriter(w, COLS, delimiter='\t', extrasaction='ignore')
    if not done:
        wr.writeheader(); w.flush()

    def one(j):
        g, a, n, t, fmt, url = j
        for k in range(5):
            try:
                ch = pride.read_remote(url, t)
            except Exception:
                time.sleep(20 * (k + 1)); continue
            try:
                r = metrics.measure(reading.parse(ch, fmt))
            except Exception as e:
                r = {'valid': False, 'reason': 'parse %s' % e, 'n': 0, 'verdict': 'NOT EVALUABLE'}
            r.update({'class': g, 'project': a, 'file': n, 'coverage_136': r.get('cov136'), 'resolution_score': r.get('hires')})
            return r
        print('failed', a, n, flush=True)
    jobs = [j for j in jobs if (j[1], j[2]) not in done]
    print(len(jobs), 'pending', flush=True)
    with ThreadPoolExecutor(3) as ex:
        for r in ex.map(one, jobs):
            if r:
                wr.writerow(r); w.flush()


def expected(r):
    p, f = r['project'], r['file']
    if p == 'PXD014898':      # femtosecond UV cross-linking: complexes reconstituted in vitro vs chromatin of cells
        return 'DNA (reconstituted complexes)' if re.match(r'(NF1|Nucleosomes|TBP)', f) else 'cellular chromatin'
    if p == 'PXD048145':      # RNA-protein cross-links enriched from E. coli (all files RNA_*)
        return 'RNA'
    if r['class'] == 'chromatin' or p in ('PXD025339', 'PXD061281', 'PXD050381', 'PXD055129'):
        return 'cellular chromatin'         # ChIP-MS/RIME and iPOND: DNA together with cellular RNA
    return {'RNA': 'RNA', 'DNA': 'DNA (probe pull-down)', 'nucleotide': 'nucleotide only'}[r['class']]


def analyse():
    R = [r for r in csv.DictReader(open('type_validation.tsv', encoding='utf-8'), delimiter='\t')]
    val = [r for r in R if r['valid'] == 'True']
    print('%d files measured from %d projects; %d valid from %d projects'
          % (len(R), len({r['project'] for r in R}), len(val), len({r['project'] for r in val})))
    con = [r for r in val if float(r['nb10']) >= 0.01]
    print('%d valid files with nb10 >= 1 %% (%d projects)\n' % (len(con), len({r['project'] for r in con})))
    T = defaultdict(Counter); P = defaultdict(set)
    for r in con:
        e = expected(r); T[e][r['type']] += 1; P[e].add(r['project'])
    print('%-30s %5s %5s %5s %5s %5s  projects' % ('expected', 'n', 'RNA', 'DNA', 'mixed', 'undet'))
    for e in ['RNA', 'DNA (reconstituted complexes)', 'DNA (probe pull-down)', 'cellular chromatin', 'nucleotide only']:
        c = T[e]
        print('%-30s %5d %5d %5d %5d %5d  %s' % (e, sum(c.values()), c['RNA'], c['DNA'], c['mixed'], c['undetermined'], ' '.join(sorted(P[e]))))
    print('\nBy contamination level (files of known type: RNA and reconstituted DNA complexes):')
    for lo, hi in [(0.01, 0.05), (0.05, 0.10), (0.10, 1.01)]:
        s = [r for r in con if expected(r) in ('RNA', 'DNA (reconstituted complexes)') and lo <= float(r['nb10']) < hi]
        ok = sum((expected(r) == 'RNA' and r['type'] == 'RNA') or (expected(r).startswith('DNA') and r['type'] == 'DNA') for r in s)
        wrong = sum((expected(r) == 'RNA' and r['type'] == 'DNA') or (expected(r).startswith('DNA') and r['type'] == 'RNA') for r in s)
        print('   nb10 %3.0f-%3.0f %%: %2d files, correct %2d, opposite type %d, mixed/undetermined %d'
              % (100 * lo, 100 * min(hi, 1), len(s), ok, wrong, len(s) - ok - wrong))
    with open('table_s11.tsv', 'w', encoding='utf-8') as f:
        f.write('project\tfile\texpected\tvalid\treason\tn_MS2\tnb10\trna_fragments\tdna_fragments\tcall\n')
        for r in sorted(R, key=lambda r: (r['project'], r['file'])):
            v = r['valid'] == 'True'
            f.write('\t'.join([r['project'], r['file'], expected(r), r['valid'], r['reason'], r['n'], r['nb10'],
                               r['rna_fragments'] if v else '', r['dna_fragments'] if v else '', r['type'] if v else '']) + '\n')
    print('\ntable_s11.tsv: %d files' % len(R))


if __name__ == '__main__':
    {'search': search, 'plan': plan, 'measure': measure, 'analyse': analyse}[sys.argv[1]]()
