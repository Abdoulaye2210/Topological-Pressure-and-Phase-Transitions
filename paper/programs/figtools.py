"""figtools.py: common tools of the programs p1_figures.py ... p6_figures.py, which draw the picture files of the papers.

The axes, the curves with few points, the texts and the legends of the figures are drawn by TeX in the papers. These programs
draw the parts which TeX cannot draw well: surfaces, colour maps, large families of curves and sets with many pieces.

Shades.  The figures are grey.  Curves are drawn in the dark grey INK, ink in TeX; black!p in TeX is the grey 1 - .60 p/100, here grey(p).
The scales are the same in all six Parts:
  'family'     the order in a family of lines, from dark to light
  'density'    densities and masses, from white to dark
  'signed'     quantities with a sign, from dark (negative) to light (positive)
  'direction'  angles: dark on the right, light on the left"""
import ctypes
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_f = ctypes.c_float
_pf, _pi = np.ctypeslib.ndpointer(np.float32, flags='C'), np.ctypeslib.ndpointer(np.int32, flags='C')


def cmap(name, t):
    """colour (red, green, blue in [0,1]) of the map at t in [0,1]"""
    m = MAPS[name]
    t = np.clip(np.asarray(t, float), 0, 1) * (len(m) - 1)
    i = np.minimum(t.astype(int), len(m) - 2)
    return m[i] + (t - i)[..., None] * (m[i + 1] - m[i])


def _ramp(a, b, n=256):
    """n greys from a to b (0 = black, 1 = white)"""
    return np.repeat(np.linspace(a, b, n)[:, None], 3, 1)


INK = .25
MAPS = dict(family=_ramp(.42, .78), density=_ramp(1., .50), signed=_ramp(.64, .98), direction=np.concatenate([_ramp(.30, .80, 128), _ramp(.80, .30, 128)]))
DARK = np.full(3, INK)


def grey(p):
    """the grey black!p of the TeX figures; the dark grey of the curves from 100 on"""
    return np.full(3, 1 - .0060 * p if p < 100 else INK)


def fine(w):
    """width of a line: widths from 1 pt on are reduced to 82 per cent, as in the TeX figures"""
    return np.where(np.asarray(w, float) < .95, w, .82 * np.asarray(w, float))


def mix(c, w):
    """w parts of the colour c with 1 - w parts of white, as c!w in TeX"""
    return 1 - w * (1 - np.asarray(c, float))


# ---------------------------------------------------------------- picture files
def neutral(name, q):
    """stops if the picture is not grey"""
    if np.ptp(q[..., :3].astype(int), axis=2).max() > 1:
        raise SystemExit(f'FAILED: {name} is not grey')


class Out:
    """a folder of picture files"""
    def __init__(self, folder):
        self.dir = folder

    def path(self, name):
        f = os.path.join(self.dir, name)
        os.makedirs(os.path.dirname(f), exist_ok=True)
        return f

    def image(self, name, a, dpi=600):
        """array (rows from the top) of grey values in [0,1], three equal channels and perhaps the opacity, as PNG with one channel"""
        from PIL import Image
        q = (np.clip(a, 0, 1) * 255 + .5).astype(np.uint8)
        neutral(name, q)
        Image.fromarray(q[..., [0, 3]] if q.shape[2] == 4 else q[..., 0], 'LA' if q.shape[2] == 4 else 'L').save(self.path(name), dpi=(dpi, dpi))

    def bar(self, name, colours, vertical=True):
        """strip of the 256 given colours (from 0 to 1) for a colour bar"""
        c = np.asarray(colours, float)
        self.image(name, np.repeat(c[::-1][:, None, :] if vertical else c[None], 4, 1 if vertical else 0))


def one_channel(name):
    """writes the PDF file again with grey values in place of three equal components; stops if a colour is left.
    The transparency group of the page keeps its colour space RGB: LaTeX passes it on to the page of the paper, where the links are blue"""
    import pypdf
    from pypdf.generic import ArrayObject, FloatObject, NameObject
    num = rb'([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+'
    w = pypdf.PdfWriter(clone_from=name)

    def two(m, op):
        if len({round(float(x), 4) for x in m.groups()}) > 1:
            raise SystemExit(f'FAILED: {name} is not grey')
        return m[1] + b' ' + op

    def grey_function(f):
        for k in ('/C0', '/C1'):
            if k in f:
                if len({round(float(x), 4) for x in f[k]}) > 1:
                    raise SystemExit(f'FAILED: {name} is not grey')
                f[NameObject(k)] = ArrayObject([FloatObject(f[k][0])])
        for g in f.get('/Functions', []):
            grey_function(g.get_object())
        if '/Range' in f:
            f[NameObject('/Range')] = ArrayObject(f['/Range'][:2])
    for x in w._objects:
        x = x.get_object() if x is not None else None
        if not isinstance(x, pypdf.generic.DictionaryObject):
            continue
        if '/ShadingType' in x:
            x[NameObject('/ColorSpace')] = NameObject('/DeviceGray')
            grey_function(x['/Function'].get_object())
        if isinstance(x, pypdf.generic.StreamObject) and x.get('/Subtype') != '/Image' and '/FunctionType' not in x and x.get('/Type') not in ('/ObjStm', '/XRef', '/Metadata'):
            d = x.get_data()
            e = re.sub(num + rb'RG\b', lambda m: two(m, b'G'), re.sub(num + rb'rg\b', lambda m: two(m, b'g'), d))
            if e != d:
                x.set_data(e)
    for p in w.pages:
        p.compress_content_streams()
    w.write(name)


class Vector:
    """vector layer (PDF) of width w and height h in cm, with data coordinates x0..x1, y0..y1"""
    def __init__(self, out, name, w, h, x0=0., x1=1., y0=0., y1=1.):
        import cairocffi as cairo
        self.c, self.k, self.name = cairo, 72 / 2.54, name
        self.file = out.path(name)
        self.s = cairo.PDFSurface(self.file, w * self.k, h * self.k)
        self.s.restrict_to_version(cairo.PDF_VERSION_1_5)
        self.s.set_metadata(cairo.PDF_METADATA_CREATE_DATE, '2026-12-25T00:00:00')
        self.g = cairo.Context(self.s)
        self.a = (w * self.k / (x1 - x0), -x0 * w * self.k / (x1 - x0), -h * self.k / (y1 - y0), y1 * h * self.k / (y1 - y0))
        self.g.set_line_join(cairo.LINE_JOIN_ROUND)

    def p(self, x, y):
        return self.a[0] * x + self.a[1], self.a[2] * y + self.a[3]

    def rect(self, x0, y0, x1, y1, fill, edge=None, lw=.2, alpha=1.):
        (a, b), (c, d) = self.p(x0, y0), self.p(x1, y1)
        self.g.rectangle(min(a, c), min(b, d), abs(c - a), abs(d - b))
        self._paint(fill, edge, lw, alpha)

    def poly(self, P, fill=None, edge=None, lw=.3, alpha=1., close=True, dash=None, cap=None):
        for i, q in enumerate(P):
            (self.g.move_to if i == 0 else self.g.line_to)(*self.p(*q))
        if close:
            self.g.close_path()
        self.g.set_dash(dash or [])
        self.g.set_line_cap(self.c.LINE_CAP_ROUND if cap == 'round' else self.c.LINE_CAP_BUTT)
        self._paint(fill, edge, lw, alpha)

    def gradient_map(self, P, a, b, col, n=64):
        """polygon with the colour col(t) at the points whose projection to the segment from a to b has the parameter t"""
        q = self.c.LinearGradient(*self.p(*a), *self.p(*b))
        for i in range(n + 1):
            q.add_color_stop_rgb(i / n, *map(float, col(i / n)))
        for i, u in enumerate(P):
            (self.g.move_to if i == 0 else self.g.line_to)(*self.p(*u))
        self.g.close_path()
        self.g.set_source(q)
        self.g.fill()

    def graded(self, P, cols, lw):
        """curve through the points P with the colour cols[i] on its i-th segment"""
        self.g.set_dash([])
        self.g.set_line_width(float(fine(lw)))
        self.g.set_line_cap(self.c.LINE_CAP_BUTT)
        q = [self.p(*u) for u in P]
        for i, c in enumerate(cols):
            (a, b), (c1, d) = q[i], q[i + 1]
            if i + 2 < len(q):                                       # a small overlap hides the joints
                k = .35 / max(math.hypot(c1 - a, d - b), 1e-9)
                c1, d = c1 + k * (c1 - a), d + k * (d - b)
            self.g.move_to(a, b)
            self.g.line_to(c1, d)
            self.g.set_source_rgba(*map(float, c), 1)
            self.g.stroke()

    def dot(self, x, y, r, fill, edge=None, lw=.2, alpha=1.):
        """disc of radius r in points"""
        a, b = self.p(x, y)
        self.g.new_sub_path()
        self.g.arc(a, b, r, 0, 2 * math.pi)
        self._paint(fill, edge, lw, alpha)

    def _paint(self, fill, edge, lw, alpha):
        if fill is not None:
            self.g.set_source_rgba(*map(float, fill), alpha)
            (self.g.fill_preserve if edge is not None else self.g.fill)()
        if edge is not None:
            self.g.set_source_rgba(*map(float, edge), alpha)
            self.g.set_line_width(float(fine(lw)))
            self.g.stroke()

    def close(self):
        self.s.finish()
        one_channel(self.file)


# ---------------------------------------------------------------- three-dimensional scenes
def compiled(name, *options):
    """the C program <name>.c of this folder as a shared library; it is compiled when there is none or an older one"""
    src, so = os.path.join(HERE, name + '.c'), os.path.join(HERE, name + '.so')
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        new = f'{so}.{os.getpid()}'
        subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', *options, '-shared', '-fPIC', '-o', new, src, '-lm'], check=True)
        os.replace(new, so)
    return ctypes.CDLL(so)


def _lib():
    return compiled('surface_render')


def lin(c):
    c = np.asarray(c, float)
    return np.where(c <= .04045, c / 12.92, ((c + .055) / 1.055) ** 2.4)


def srgb(c):
    c = np.clip(c, 0, 1)
    return np.where(c <= .0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - .055)


class Scene:
    """orthographic view from azimuth az and elevation el (degrees); u: cm per unit; the picture is w x h cm, and the
    point c of space is at the place o (in cm from the lower left corner)"""
    def __init__(self, az, el, u, w, h, c=(0, 0, 0), o=None, dpi=500, ss=3, light=(-.45, .55, .75), ao=.55, aorad=.35, soft=9.):
        A, E = math.radians(az), math.radians(el)
        self.R = np.array([[-math.sin(A), math.cos(A), 0], [-math.sin(E) * math.cos(A), -math.sin(E) * math.sin(A), math.cos(E)],
                           [math.cos(E) * math.cos(A), math.cos(E) * math.sin(A), math.sin(E)]])
        self.u, self.w, self.h, self.c, self.dpi, self.ss = u, w, h, np.array(c, float), dpi, ss
        self.o = np.array(o if o else (w / 2, h / 2), float)
        self.light = np.array(light, float) / np.linalg.norm(light)
        self.ao, self.aorad, self.soft = ao, aorad, soft
        self.T, self.id, self.mats = [], [], []

    def pos(self, p):
        """place of the point p of space in the picture, in cm from the lower left corner"""
        q = self.R @ (np.asarray(p, float) - self.c) * self.u
        return float(q[0] + self.o[0]), float(q[1] + self.o[1])

    def at(self, p):
        return '(%.3f,%.3f)' % self.pos(p)

    def material(self, ds1=0., w1=0., ds2=0., w2=0., line=(1, 1, 1, .5), amb=.42, dif=.62, spec=.06, shin=30., shadow=True, cast=True, ao=True):
        l = list(lin(line[:3])) + [line[3]]
        k = self.dpi / 72 * self.ss
        self.mats.append([ds1, w1 * k, ds2, w2 * k] + l + [amb, dif, spec, shin, float(shadow), float(cast), float(ao), 0.])
        return len(self.mats) - 1

    def tri(self, P, N, col, alpha, m, s=None):
        """P, N: arrays (t,3,3); col: (3,) or (t,3,3); s: (t,3,2)"""
        P = np.asarray(P, float)
        t = len(P)
        C = np.broadcast_to(lin(col) if np.ndim(col) == 1 else lin(col), (t, 3, 3))
        S = np.zeros((t, 3, 2)) if s is None else s
        self.T.append(np.concatenate([P, np.asarray(N, float), C, np.broadcast_to(np.reshape(alpha, (-1, 1, 1)) if np.ndim(alpha) else alpha, (t, 3, 1)), S], 2))
        self.id.append(np.full(t, m, np.int32))

    def grid(self, X, Y, Z, col, m, alpha=1., s1=None, s2=None, mask=None):
        """surface on a rectangular grid; col: (3,) or array (...,3); mask: which vertices are kept"""
        P = np.stack([X, Y, Z], -1)
        du, dv = np.gradient(P, axis=0), np.gradient(P, axis=1)
        N = np.cross(du, dv)
        N /= np.linalg.norm(N, axis=-1, keepdims=True) + 1e-30
        n0, n1 = X.shape
        i = np.arange(n0 * n1).reshape(n0, n1)
        a, b, c, d = i[:-1, :-1].ravel(), i[1:, :-1].ravel(), i[1:, 1:].ravel(), i[:-1, 1:].ravel()
        F = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
        if mask is not None:
            F = F[mask.ravel()[F].all(1)]
        S = np.stack([np.zeros_like(X) if s1 is None else s1, np.zeros_like(X) if s2 is None else s2], -1).reshape(-1, 2)
        K = col if np.ndim(col) == 1 else np.asarray(col).reshape(-1, 3)[F]
        self.tri(P.reshape(-1, 3)[F], N.reshape(-1, 3)[F], K, alpha, m, S[F])

    def polygon(self, Q, col, m, alpha=1.):
        """flat convex polygon"""
        Q = np.asarray(Q, float)
        n = np.cross(Q[1] - Q[0], Q[2] - Q[0])
        T = np.array([[Q[0], Q[i], Q[i + 1]] for i in range(1, len(Q) - 1)])
        self.tri(T, np.broadcast_to(n / np.linalg.norm(n), T.shape), col, alpha, m)

    def tube(self, P, r, col, m, k=10, closed=False):
        """curve through the points P as a tube of radius r (in cm on the page)"""
        P = np.asarray(P, float)
        keep = np.r_[True, np.linalg.norm(np.diff(P, axis=0), axis=1) > 1e-9]
        P = P[keep]
        if len(P) < 2:
            return
        T = np.gradient(P, axis=0)
        T /= np.linalg.norm(T, axis=1, keepdims=True) + 1e-30
        v = np.array([0, 0, 1.]) if abs(T[0][2]) < .9 else np.array([1., 0, 0])
        U = np.zeros_like(P)
        u = np.cross(T[0], v)
        for i in range(len(P)):
            u = u - T[i] * (u @ T[i])
            u /= np.linalg.norm(u) + 1e-30
            U[i] = u
        W = np.cross(T, U)
        a = np.linspace(0, 2 * np.pi, k + 1)
        D = U[:, None] * np.cos(a)[None, :, None] + W[:, None] * np.sin(a)[None, :, None]
        Q = P[:, None] + .82 * r / self.u * D
        n0, n1 = Q.shape[:2]
        i = np.arange(n0 * n1).reshape(n0, n1)
        A, B, C, E = i[:-1, :-1].ravel(), i[1:, :-1].ravel(), i[1:, 1:].ravel(), i[:-1, 1:].ravel()
        F = np.concatenate([np.stack([A, B, C], 1), np.stack([A, C, E], 1)])
        K = col if np.ndim(col) == 1 else np.repeat(np.asarray(col)[keep][:, None], n1, 1).reshape(-1, 3)[F]
        self.tri(Q.reshape(-1, 3)[F], D.reshape(-1, 3)[F], K, 1., m)

    def ball(self, p, r, col, m, k=20):
        """sphere of radius r (in cm on the page)"""
        th, ph = np.meshgrid(np.linspace(1e-3, np.pi - 1e-3, k), np.linspace(0, 2 * np.pi, 2 * k), indexing='ij')
        N = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1)
        Q = np.asarray(p, float) + r / self.u * N
        i = np.arange(th.size).reshape(th.shape)
        A, B, C, E = i[:-1, :-1].ravel(), i[1:, :-1].ravel(), i[1:, 1:].ravel(), i[:-1, 1:].ravel()
        F = np.concatenate([np.stack([A, B, C], 1), np.stack([A, C, E], 1)])
        self.tri(Q.reshape(-1, 3)[F], N.reshape(-1, 3)[F], col, 1., m)

    def render(self):
        """array (rows from the top) of rgba values"""
        T = np.concatenate(self.T)
        k = self.dpi / 2.54 * self.ss
        W, H = int(round(self.w * self.dpi / 2.54)) * self.ss, int(round(self.h * self.dpi / 2.54)) * self.ss
        V = T.copy()
        V[..., :3] = ((T[..., :3] - self.c) @ self.R.T * self.u + np.array([self.o[0], self.o[1], 0])) * k
        V[..., 3:6] = T[..., 3:6] @ self.R.T
        V = np.ascontiguousarray(V.reshape(-1, 12), np.float32)
        I = np.ascontiguousarray(np.concatenate(self.id), np.int32)
        M = np.array(self.mats, np.float32)
        L = np.array(self.light, np.float32)
        out = np.zeros((H, W, 4), np.float32)
        f = _lib().render
        pf = np.ctypeslib.ndpointer(np.float32, flags='C')
        f.argtypes = [ctypes.c_int] * 3 + [pf, np.ctypeslib.ndpointer(np.int32, flags='C'), pf, pf] + [ctypes.c_float] * 3 + [pf]
        f(W, H, len(I), V, I, M, L, self.aorad * k, self.ao, self.soft, out)
        s = self.ss
        A = out.reshape(H // s, s, W // s, s, 4).mean((1, 3))[::-1]
        al = A[..., 3:]
        return np.concatenate([srgb(np.where(al > 1e-6, A[..., :3] / np.maximum(al, 1e-6), 0)), al], -1)

    def save(self, out, name):
        out.image(name, self.render(), self.dpi)


# ---------------------------------------------------------------- the pictures of one Part
class Part:
    """out: the folder ../Part<n>/figures beside the LaTeX source, or $FIGURES_OUT/Part<n>/figures"""
    def __init__(self, n):
        root = os.environ.get('FIGURES_OUT', os.path.join(HERE, '..'))
        self.n = n
        self.out = Out(os.path.join(root, f'Part{n}', 'figures'))
        self._data = os.path.join(root, 'data') if 'FIGURES_OUT' in os.environ else os.path.join(HERE, 'data')

    def data(self, name):
        """path of a table in the folder data"""
        os.makedirs(self._data, exist_ok=True)
        return os.path.join(self._data, name)


def check(name, cond, info=''):
    """a check of the data of a figure; the program stops if it fails"""
    print(('ok   ' if cond else 'FAIL ') + name + ('   ' + str(info) if info != '' else ''))
    if not cond:
        raise SystemExit('FAILED: ' + name)


def run(figures):
    """the figures named on the command line, or all"""
    want = [a for a in sys.argv[1:] if not a.startswith('-')]
    for name, f in figures.items():
        if not want or name in want:
            f()


# ---------------------------------------------------------------- picture layers with many curves, densities and graded areas
def _threads():
    f = compiled('threads').threads
    f.argtypes = [ctypes.c_int] * 3 + [_pi, _pf, _pf, ctypes.c_int, _pf]
    return f


class Sheet:
    """raster layer of width w and height h in cm, with data coordinates x0..x1, y0..y1 (logx, logy: decimal logarithms)"""
    def __init__(self, out, name, w, h, x0=0., x1=1., y0=0., y1=1., dpi=500, paper=(1, 1, 1)):
        self.out, self.name, self.dpi, self.w, self.h = out, name, dpi, w, h
        self.W, self.H = int(round(w / 2.54 * self.dpi)), int(round(h / 2.54 * self.dpi))
        self.x0, self.x1, self.y0, self.y1 = x0, x1, y0, y1
        self.img = np.ones((self.H, self.W, 3), np.float32) * np.array(paper, np.float32)

    def px(self, P):
        P = np.asarray(P, float)
        return np.stack([(P[..., 0] - self.x0) / (self.x1 - self.x0) * self.W, (self.y1 - P[..., 1]) / (self.y1 - self.y0) * self.H], -1)

    def grid(self, ss=1):
        """data coordinates of the centres of the pixels (ss x ss points in every pixel), rows from the top"""
        x = self.x0 + (self.x1 - self.x0) * (np.arange(self.W * ss) + .5) / (self.W * ss)
        y = self.y1 - (self.y1 - self.y0) * (np.arange(self.H * ss) + .5) / (self.H * ss)
        return np.meshgrid(x, y)

    def down(self, a, ss):
        return a.reshape(self.H, ss, self.W, ss, *a.shape[2:]).mean((1, 3))

    def threads(self, curves, cols, lw=.4, alpha=.5, mean=None):
        """curves: list of (n,2) arrays; cols: a colour, or a list of colours or of (n,3) arrays; lw in points (also a list, or
        a list of arrays); mean = None: one over the other; mean = k: average colour, strength 1 - exp(-k sum of the opacities)"""
        curves = [np.asarray(c, float) for c in curves]
        n = [len(c) for c in curves]
        st = np.r_[0, np.cumsum(n)].astype(np.int32)
        P = np.zeros((st[-1], 6), np.float32)
        P[:, :2] = self.px(np.concatenate(curves))
        one = not isinstance(cols, list)
        for i in range(len(curves)):
            s = slice(st[i], st[i + 1])
            P[s, 2:5] = cols if one else cols[i]
            P[s, 5] = fine(lw if np.ndim(lw) == 0 else lw[i])
        P[:, 5] *= .5 * self.dpi / 72
        A = np.broadcast_to(np.asarray(alpha, np.float32), (len(curves),)).copy()
        if mean is None:
            _threads()(self.W, self.H, len(curves), st, P, A, 0, self.img)
        else:
            b = np.zeros((self.H, self.W, 4), np.float32)
            _threads()(self.W, self.H, len(curves), st, P, A, 1, b)
            a = 1 - np.exp(-mean * b[..., :1])
            self.img += a * (b[..., 1:] / np.maximum(b[..., :1], 1e-6) - self.img)

    def mask(self, P, holes=()):
        """coverage of the pixels by the polygon P (minus the polygons holes)"""
        import cairocffi as cairo
        q = cairo.ImageSurface(cairo.FORMAT_A8, self.W, self.H)
        g = cairo.Context(q)
        g.set_antialias(cairo.ANTIALIAS_BEST)
        g.set_fill_rule(cairo.FILL_RULE_EVEN_ODD)
        for R in (P, *holes):
            for i, (x, y) in enumerate(self.px(R)):
                (g.move_to if i == 0 else g.line_to)(float(x), float(y))
            g.close_path()
        g.fill()
        q.flush()
        return (np.frombuffer(bytes(q.get_data()), np.uint8).reshape(self.H, q.get_stride())[:, :self.W] / 255).astype(np.float32)

    def paint(self, col, m=None, alpha=1.):
        """col: a colour or an array of colours of the size of the sheet; m: coverage (mask); alpha: number or array"""
        a = (np.ones((self.H, self.W), np.float32) if m is None else m) * alpha
        self.img += a[..., None].astype(np.float32) * (np.asarray(col, np.float32) - self.img)

    def fill(self, P, col, alpha=1., holes=()):
        self.paint(col, self.mask(P, holes), alpha)

    def stripes(self, m, col=(1, 1, 1), alpha=1., step=3., width=1., angle=45.):
        """parallel stripes in the part of the sheet with the coverage m; step and width in points, angle in degrees from the horizontal"""
        X, Y = np.meshgrid(np.arange(self.W) + .5, self.H - np.arange(self.H) - .5)
        k, t = self.dpi / 72, math.radians(angle)
        u = (Y * math.cos(t) - X * math.sin(t)) / k
        d = np.abs((u / step) % 1. - .5) * step                      # distance from the middle of the stripe, in points
        self.paint(col, m * np.clip((width / 2 - d) * k + .5, 0, 1).astype(np.float32), alpha)

    def dots(self, X, r, cols, alpha=1., edge=None, lw=.3):
        """discs with centres X and radius r in points"""
        X = np.asarray(X, float)
        one = not isinstance(cols, list)
        eps = 1e-4 * (self.x1 - self.x0) / self.W
        c = [np.array([p, p + (eps, 0)]) for p in X]
        rr = np.broadcast_to(np.asarray(r, float), (len(X),))
        if edge is not None:
            self.threads(c, edge, list(2 * rr + 2 * lw), alpha)
        self.threads(c, cols if one else list(cols), list(2 * rr), alpha)

    def save(self, quality=93):
        """PNG, or JPEG where the picture has so much detail that a PNG file would be much larger"""
        from PIL import Image
        q = (np.clip(self.img, 0, 1) * 255 + .5).astype(np.uint8)
        neutral(self.name, q)
        q = Image.fromarray(q[..., 0], 'L')
        base = os.path.splitext(self.name)[0]
        for e in ('.png', '.jpg'):
            f = os.path.join(self.out.dir, base + e)
            if os.path.exists(f):
                os.remove(f)
        p, j = self.out.path(base + '.png'), self.out.path(base + '.jpg')
        q.save(p, dpi=(self.dpi, self.dpi))
        q.save(j, quality=quality, dpi=(self.dpi, self.dpi))
        use = '.png' if os.path.getsize(p) < max(1.15 * os.path.getsize(j), 1.2e5) else '.jpg'
        os.remove(j if use == '.png' else p)


def dashes(P, on, off):
    """the dashes of the lengths on and off (in the units of the points) of the curve through the points P"""
    P = np.asarray(P, float)
    L = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    out, t = [], 0.
    while t < L[-1] - 1e-9:
        u = min(t + on, L[-1])
        q = np.r_[t, L[(L > t) & (L < u)], u]
        out.append(np.stack([np.interp(q, L, P[:, i]) for i in (0, 1)], 1))
        t += on + off
    return out


# ---------------------------------------------------------------- the hyperbolic automorphism of the torus and a nonlinear map
GM = (1 + math.sqrt(5)) / 2
EU, ES = np.array([GM, 1.]) / math.hypot(GM, 1), np.array([1., -GM]) / math.hypot(GM, 1)      # eigenvectors of the matrix (2 1; 1 1)


def conjugacy(X, d=.6, K=24, steps=300):
    """the conjugacy h between f_C, C = (2 1; 1 1), and g_d = f_C o (x_1, x_2 + d/(2 pi) sin 2 pi x_1), lifted to the plane:
    h(x) = x + u(x) with C u(x) + (d/2 pi) sin(2 pi (x + u(x))_1) (1,1) = u(C x)"""
    C, Ci = np.array([[2, 1], [1, 1]]), np.array([[1, -1], [-1, 2]])
    W, tw = np.array([1., 1.]), 2 * math.pi
    X = np.asarray(X, float)
    o = [None] * (2 * K + 1)
    o[K] = X % 1.
    for k in range(K):
        o[K + k + 1] = (o[K + k] @ C.T) % 1.
        o[K - k - 1] = (o[K - k] @ Ci.T) % 1.
    f = np.array([q[:, 0] for q in o])
    uu, us = np.zeros_like(f), np.zeros_like(f)
    for _ in range(steps):
        s = d / tw * np.sin(tw * (f + EU[0] * uu + ES[0] * us))
        a, b = np.zeros_like(uu), np.zeros_like(us)
        a[:-1] = (uu[1:] - (W @ EU) * s[:-1]) / GM ** 2
        b[1:] = us[:-1] / GM ** 2 + (W @ ES) * s[:-1]
        e = max(np.abs(a - uu).max(), np.abs(b - us).max())
        uu, us = a, b
        if e < 1e-12:
            break
    return X + uu[K][:, None] * EU + us[K][:, None] * ES


def leaf(U, S, d=.6):
    """points h(U e_u + S e_s) of the nonlinear map; U and S arrays of the same shape (or numbers); result (..., 2)"""
    U, S = np.broadcast_arrays(np.asarray(U, float), np.asarray(S, float))
    X = U.ravel()[:, None] * EU + S.ravel()[:, None] * ES
    return conjugacy(X, d).reshape(U.shape + (2,))
