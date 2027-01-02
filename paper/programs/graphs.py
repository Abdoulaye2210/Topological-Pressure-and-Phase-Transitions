"""Helper of the programs p1_graphs.py to p6_graphs.py.

A program computes the points of the curves of the figures and hands them to Figure objects.
    python pN_graphs.py               compares the computed points with the coordinates printed in the LaTeX source
    python pN_graphs.py --write DIR   writes the points, in the form in which the source contains them, to DIR
The coordinates of a curve are the pairs (x,y) between the braces of 'coordinates {...}'. Straight segments are written
'(x,y) -- (x,y)' and rectangles '(x,y) rectangle (x,y)'.
"""
import os
import re
import sys

ROMAN = {1: 'I', 2: 'II', 3: 'III', 4: 'IV', 5: 'V', 6: 'VI'}
FAIL = []
COUNT = [0, 0]                                        # figures, points
PAIR = re.compile(r'\(\s*(-?[0-9.]+(?:e[-+]?\d+)?)\s*,\s*(-?[0-9.]+(?:e[-+]?\d+)?)\s*\)')


def tex_source(n):
    """Path of the LaTeX source of Part n: $SERIES_TEX_DIR, else beside this file, else ../Part<n>, else ../../out/P<n>."""
    name = f'Part_{ROMAN[n]}.tex'
    here = os.path.dirname(os.path.abspath(__file__))
    cands = [os.path.join(os.environ['SERIES_TEX_DIR'], name)] if os.environ.get('SERIES_TEX_DIR') else []
    cands += [os.path.join(here, name), os.path.join(here, '..', f'Part{n}', name), os.path.join(here, '..', '..', 'out', f'P{n}', name)]
    for c in cands:
        if os.path.exists(c):
            return c
    raise FileNotFoundError(f'{name} not found; set SERIES_TEX_DIR')


def number(v, d):
    """v with d decimals, or with d+1 significant digits in the form 1.23e-05 if d is written as 'e2'."""
    if isinstance(d, str):
        return f'%.{int(d[1:])}e' % v
    s = f'%.{d}f' % v
    if '.' in s:
        s = s.rstrip('0').rstrip('.')
    return '0' if s in ('-0', '') else s


def ok(name, cond, info=''):
    print(('ok   ' if cond else 'FAIL ') + name + ('   ' + str(info) if info != '' else ''))
    if not cond:
        FAIL.append(name)


class Figure:
    """The curves of one figure: add(name, points, digits of x, digits of y), then done().
    With kind = '--' or 'rectangle' the points are taken in pairs, one pair for each segment or rectangle."""

    def __init__(self, part, label):
        self.part, self.label, self.lists = part, label, []

    def add(self, name, points, dx, dy, kind=''):
        self.lists.append((name, [(float(x), float(y)) for x, y in points], dx, dy, kind))
        return self

    @staticmethod
    def unit(text):
        """One unit of the last printed digit."""
        m = re.fullmatch(r'-?\d*\.?(\d*)(?:e([-+]?\d+))?', text)
        return 10.0 ** (-len(m.group(1)) + int(m.group(2) or 0))

    def done(self):
        COUNT[0] += 1
        COUNT[1] += sum(len(p) for _, p, _, _, _ in self.lists)
        if '--write' in sys.argv:
            d = sys.argv[sys.argv.index('--write') + 1]
            os.makedirs(d, exist_ok=True)
            for name, pts, dx, dy, kind in self.lists:
                txt = [f'({number(x, dx)},{number(y, dy)})' for x, y in pts]
                if kind:
                    txt = [f'{p} {kind} {q}' for p, q in zip(txt[::2], txt[1::2])]
                with open(os.path.join(d, f'{self.label[4:]}.{name}.txt'.replace('/', ' over ')), 'w', encoding='utf-8') as fh:
                    fh.write(('\n' if kind else ' ').join(txt))
            return
        src = open(tex_source(self.part), encoding='utf-8').read()
        k = src.index('\\label{' + self.label + '}')
        body = src[src.rindex('\\begin{figure}', 0, k):k]
        body = re.sub(r'(?m)^\s*%.*$', '', body)
        curves = [PAIR.findall(m) for m in re.findall(r'coordinates\s*\{([^}]*)\}', body)]
        for name, pts, dx, dy, kind in self.lists:
            best, printed = None, curves
            if kind:                                  # all pairs of this kind in the order of the source, cut to the length
                both = re.findall(PAIR.pattern + r'\s*' + kind + r'\s*' + PAIR.pattern, body)
                flat = [q for t in both for q in ((t[0], t[1]), (t[2], t[3]))]
                printed = [flat[i:i + len(pts)] for i in range(0, len(flat) - len(pts) + 1, 2)]
            for pr in printed:
                if len(pr) != len(pts):
                    continue
                # 1.02 units of the last digit: the printed numbers are rounded, and computers differ in the last place
                dev = max(max(abs(float(a) - x) / max(self.unit(a), 10.0 ** (-dx) if not isinstance(dx, str) else 0),
                              abs(float(b) - y) / max(self.unit(b), 10.0 ** (-dy) if not isinstance(dy, str) else 0))
                          for (a, b), (x, y) in zip(pr, pts))
                best = dev if best is None else min(best, dev)
            ok(f'{self.label}: {name}', best is not None and best <= 1.02,
               f'{len(pts)} points' if best is not None and best <= 1.02 else f'largest deviation {best}')


def typed(part, items):
    """Constants which are typed into the drawings: pairs (text, value). The text is the value, rounded to its last digit,
    and it stands in a drawing of the LaTeX source."""
    bad = [t for t, v in items if abs(float(t) - v) > 0.501 * Figure.unit(t)]
    if '--write' not in sys.argv:
        src = ' '.join(re.findall(r'\\begin\{tikzpicture\}.*?\\end\{tikzpicture\}', open(tex_source(part), encoding='utf-8').read(), re.S))
        bad += [t for t, v in items if t not in src]
    ok(f'{len(items)} constants typed into the drawings', not bad, ', '.join(bad))


def finish():
    if '--write' in sys.argv:
        print(f'{COUNT[0]} figures, {COUNT[1]} points written')
    print('FAILED: ' + ', '.join(FAIL) if FAIL else f'all checks passed ({COUNT[0]} figures, {COUNT[1]} points)')
    sys.exit(1 if FAIL else 0)
