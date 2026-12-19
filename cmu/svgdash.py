"""Expand SVG stroke-dasharray into explicit dash segments.

MuPDF's SVG reader (fitz.open('svg', ...)) ignores stroke-dasharray, so a
dashed line comes out solid in the PDF.  undash() rewrites every dashed
polyline / polygon / line / rect / circle / ellipse / simple (M L Z) path
into a <path> made of the dash pieces, in the element's own user units (as
SVG dashes are), keeping its transform and other attributes.  A filled
element keeps its fill as a separate unstroked copy.
"""
import math
import re

_EL = re.compile(r'<(polyline|polygon|line|rect|circle|ellipse|path)\b([^>]*?)/>')
_AT = re.compile(r'([A-Za-z_:][-\w:.]*)="([^"]*)"')
_NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')


def _nums(s):
    return [float(x) for x in _NUM.findall(s)]


def _pairs(v):
    return list(zip(v[0::2], v[1::2]))


def _ring(cx, cy, rx, ry, n=96):
    return [(cx + rx * math.cos(2 * math.pi * i / n),
             cy + ry * math.sin(2 * math.pi * i / n)) for i in range(n + 1)]


def _paths(tag, a):
    """Vertex lists (each an open polyline) of the element's outline, or
    None when the geometry is not understood."""
    f = lambda k: float(a.get(k, 0) or 0)       # noqa: E731
    if tag == 'polyline':
        return [_pairs(_nums(a.get('points', '')))]
    if tag == 'polygon':
        p = _pairs(_nums(a.get('points', '')))
        return [p + p[:1]] if p else []
    if tag == 'line':
        return [[(f('x1'), f('y1')), (f('x2'), f('y2'))]]
    if tag == 'rect':
        x, y, w, h = f('x'), f('y'), f('width'), f('height')
        return [[(x, y), (x + w, y), (x + w, y + h), (x, y + h), (x, y)]]
    if tag == 'circle':
        return [_ring(f('cx'), f('cy'), f('r'), f('r'))]
    if tag == 'ellipse':
        return [_ring(f('cx'), f('cy'), f('rx'), f('ry'))]
    # path: absolute M / L / Z only
    d = a.get('d', '')
    if re.search(r'[^MLZmlz\d\s,.eE+-]', d) or re.search(r'[mlz]', d):
        return None
    out, cur = [], []
    for cmd, args in re.findall(r'([MLZ])([^MLZ]*)', d):
        pts = _pairs(_nums(args))
        if cmd == 'M':
            if len(cur) > 1:
                out.append(cur)
            cur = pts[:]
        elif cmd == 'L':
            cur += pts
        elif cur:
            cur.append(cur[0])
            out.append(cur)
            cur = [cur[0]]
    if len(cur) > 1:
        out.append(cur)
    return out


def _dash(pts, pattern):
    """Dash pieces (vertex lists) along one polyline."""
    pieces, i, left, on, cur = [], 0, pattern[0], True, [pts[0]]
    for p, q in zip(pts, pts[1:]):
        seg = math.dist(p, q)
        pos = 0.0
        while seg - pos > left:
            pos += left
            t = pos / seg
            m = (p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t)
            if on:
                cur.append(m)
                pieces.append(cur)
            else:
                cur = [m]
            on = not on
            i = (i + 1) % len(pattern)
            left = pattern[i]
        left -= seg - pos
        if on:
            cur.append(q)
        else:
            cur = [q]
    if on and len(cur) > 1:
        pieces.append(cur)
    return pieces


def _fmt(v):
    return f'{v:.2f}'.rstrip('0').rstrip('.')


def undash(svg: str) -> str:
    def sub(mm):
        tag, body = mm.group(1), mm.group(2)
        a = dict(_AT.findall(body))
        da = a.get('stroke-dasharray', '')
        pattern = [x for x in _nums(da) if x >= 0]
        if not pattern or sum(pattern) <= 0 or a.get('stroke', 'none') == 'none':
            return mm.group(0)
        if len(pattern) % 2:
            pattern *= 2
        paths = _paths(tag, a)
        if paths is None:
            return mm.group(0)
        d = ' '.join('M' + ' L'.join(f'{_fmt(x)},{_fmt(y)}' for x, y in pc)
                     for pts in paths if len(pts) > 1
                     for pc in _dash(pts, pattern))
        geo = {'points', 'x1', 'y1', 'x2', 'y2', 'x', 'y', 'width', 'height',
               'cx', 'cy', 'r', 'rx', 'ry', 'd', 'fill', 'stroke-dasharray',
               'stroke-dashoffset'}
        keep = ' '.join(f'{k}="{v}"' for k, v in a.items() if k not in geo)
        out = ''
        if a.get('fill', 'black' if tag != 'polyline' else 'none') not in ('none', ''):
            out = re.sub(r'\bstroke="[^"]*"', 'stroke="none"',
                         mm.group(0).replace(f'stroke-dasharray="{da}"', ''))
        return out + (f'<path d="{d}" fill="none" {keep}/>' if d else '')
    return _EL.sub(sub, svg)
