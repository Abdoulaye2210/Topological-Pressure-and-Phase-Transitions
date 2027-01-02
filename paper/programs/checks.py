"""Shared helpers: compare the decimal values printed in the papers with independent computations.

A printed value such as '0.8473', '1.2\\cdot10^{-3}', '5.62e-4' or '0.70379035220889...' is parsed,
its precision is read from the number of digits printed, and the computed value (an mpmath number,
or an mpmath interval for a rigorous enclosure) is rounded to the same precision. A printed value
ending in '...' is compared by truncation, all other values by rounding to nearest.
"""
import json
import re
from mpmath import mp, mpf, iv, nstr

mp.dps = 50
RESULTS = []


def parse_printed(s):
    """Return (value as mpf, exponent of the last printed digit, truncated?)."""
    t = s.strip().replace(' ', '').replace('\\ldots', '...').replace('{', '').replace('}', '')
    trunc = '...' in t
    t = t.replace('...', '')
    t = t.replace('\\cdot10^', 'e').replace('\\times10^', 'e').replace('$', '')
    m = re.fullmatch(r'([+-]?)(\d*)\.?(\d*)(?:e([+-]?\d+))?', t)
    if not m:
        raise ValueError('cannot parse ' + s)
    sign, ip, fp, ex = m.groups()
    ex = int(ex) if ex else 0
    digits = (ip or '0') + '.' + (fp or '0')
    val = mpf(f'{sign}{digits}e{ex}')
    last = -len(fp) + ex
    return val, last, trunc


ROMAN = {1: 'I', 2: 'II', 3: 'III', 4: 'IV', 5: 'V', 6: 'VI'}


def tex_source(n):
    """Path of the LaTeX source of Part n: $SERIES_TEX_DIR/Part_<roman>.tex, else ../Part<n>/Part_<roman>.tex
    next to this folder, else ../tex/Part_<roman>.tex."""
    import os
    name = f'Part_{ROMAN[n]}.tex'
    here = os.path.dirname(os.path.abspath(__file__))
    cands = []
    if os.environ.get('SERIES_TEX_DIR'):
        cands.append(os.path.join(os.environ['SERIES_TEX_DIR'], name))
    cands += [os.path.join(here, '..', f'Part{n}', name), os.path.join(here, '..', 'tex', name)]
    for c in cands:
        if os.path.exists(c):
            return c
    raise FileNotFoundError(f'{name} not found; set SERIES_TEX_DIR')


def tikz_coordinates(text):
    """All pairs (x, y) of a TikZ 'plot coordinates {...}' list."""
    return [(float(a), float(b)) for a, b in re.findall(r'\(\s*([-0-9.eE]+)\s*,\s*([-0-9.eE]+)\s*\)', text)]


def ivstr(x, n=12):
    """Print an mpmath interval as [lower, upper] with n significant digits (outward rounding not needed for display)."""
    return f'[{nstr(mpf(x.a), n)}, {nstr(mpf(x.b), n)}]'


def check(part, where, quantity, printed, value, note='', tol_ulps=0):
    """Compare a printed decimal with a computed value; record and return the verdict."""
    pv, last, trunc = parse_printed(printed)
    unit = mpf(10) ** last
    if isinstance(value, iv.mpf):
        lo, hi = mpf(value.a), mpf(value.b)
    else:
        lo = hi = mpf(value)
    if trunc:
        # printed digits are a truncation of the true value: true value in [pv, pv + unit) for pv >= 0
        ok = (lo >= pv - tol_ulps * unit) and (hi < pv + unit * (1 + tol_ulps)) if pv >= 0 else \
             (hi <= pv + tol_ulps * unit) and (lo > pv - unit * (1 + tol_ulps))
    else:
        ok = (lo >= pv - unit / 2 * (1 + 2 * tol_ulps)) and (hi <= pv + unit / 2 * (1 + 2 * tol_ulps))
    mid = (lo + hi) / 2
    if ok:
        verdict = 'OK'
    else:
        diff = abs(mid - pv) / unit
        verdict = 'last digit' if diff <= 1.5 else 'MISMATCH'
    rec = {'part': part, 'where': where, 'quantity': quantity, 'printed': printed,
           'computed': nstr(mid, 15) if lo == hi else f'[{nstr(lo, 15)}, {nstr(hi, 15)}]',
           'verdict': verdict, 'note': note}
    RESULTS.append(rec)
    return rec


def check_true(part, where, quantity, condition, detail, note=''):
    """Record a logical or exact check (an identity, an inequality, an exact count)."""
    rec = {'part': part, 'where': where, 'quantity': quantity, 'printed': '',
           'computed': detail, 'verdict': 'OK' if condition else 'MISMATCH', 'note': note}
    RESULTS.append(rec)
    return rec


def report(path_json, path_md, title):
    json.dump(RESULTS, open(path_json, 'w'), indent=1)
    lines = [f'# {title}', '', '| Where | Quantity | Printed | Computed | Verdict |', '|---|---|---|---|---|']
    for r in RESULTS:
        q = r['quantity'].replace('|', '/')
        lines.append(f"| {r['where']} | {q} | {r['printed']} | {r['computed']} | {r['verdict']}"
                     + (f" ({r['note']})" if r['note'] else '') + ' |')
    n_ok = sum(r['verdict'] == 'OK' for r in RESULTS)
    lines += ['', f'{len(RESULTS)} checks: {n_ok} OK, {len(RESULTS) - n_ok} to look at.']
    open(path_md, 'w').write('\n'.join(lines) + '\n')
    return n_ok, len(RESULTS)
