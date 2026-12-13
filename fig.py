"""Parts that all drawings of this deck use. Sizes are slide pixels."""
import html, pathlib
MAT, PAT = 'var(--mat)', 'var(--pat)'
OUT = pathlib.Path('figures')
def T(x, y, s, c='', a='start', z=24):
    """Text. `^x^` raises x. `{m:X}` is rose, `{p:X}` is blue."""
    s = html.escape(s, quote=False); out = ''; i = 0
    import re
    for m in re.finditer(r'\{([mpv]):([^}]*)\}|\^([^^]*)\^', s):
        out += s[i:m.start()]; i = m.end()
        out += f'<tspan class="{ {"m":"mat","p":"pat","v":"v"}[m[1]] }">{m[2]}</tspan>' if m[1] else f'<tspan dy="-9" class="sup">{m[3]}</tspan><tspan dy="9">&#8203;</tspan>'
    return f'<text x="{x:g}" y="{y:g}" text-anchor="{a}" class="t{z} {c}">{out + s[i:]}</text>'
def lines(x, y, ss, c='', a='start', z=24, lh=None):
    return ''.join(T(x, y + k * (lh or z * 1.3), s, c, a, z) for k, s in enumerate(ss))
def R(x, y, w, h, c='', more=''): return f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" class="{c}" {more}/>'
def C(x, y, r, c='', more=''): return f'<circle cx="{x:g}" cy="{y:g}" r="{r:g}" class="{c}" {more}/>'
def P(d, c='', more=''): return f'<path d="{d}" class="{c}" {more}/>'
def line(*p, c='ln', more=''): return P('M' + ' L'.join(f'{x:g} {y:g}' for x, y in p), c, more)
def arrow(x1, y1, x2, y2, c='ln', f='fi', more=''):
    import math
    a = math.atan2(y2 - y1, x2 - x1); bx, by = x2 - 14 * math.cos(a), y2 - 14 * math.sin(a); u, v = 8 * math.sin(a), -8 * math.cos(a)
    return P(f'M{x1:g} {y1:g} L{bx:.1f} {by:.1f}', c, more) + P(f'M{x2:g} {y2:g} L{bx + u:.1f} {by + v:.1f} L{bx - u:.1f} {by - v:.1f} Z', f)
def at(x, y, s, rot=0, k=1): return f'<g transform="translate({x:g} {y:g}) rotate({rot:g}) scale({k:g})">{s}</g>'
def pop(s, d=0, c='pop'): return f'<g class="{c}" style="--d:{d:.2f}s">{s}</g>'
def frag(s, c=''): return f'<g class="fragment {c}">{s}</g>'
def on(s, a, b=99): return f'<g class="on" data-on="{a}-{b}">{s}</g>'
def move(s, ps):
    """An item with one place for each step: (x, y, turn, scale)."""
    q = [tuple(p) + (0, 1)[len(p) - 2:] if len(p) < 4 else tuple(p) for p in ps]
    return f'<g class="move" data-at="{";".join(",".join(f"{v:g}" for v in p) for p in q)}">{s}</g>'
def tid(color, L, side, tip=None, tips='', w=13):
    """One chromatid. side -1 is the left one, 1 the right one. `tip` gives the lower end a different color."""
    h, b = L / 2, 8 * side
    d = f'M{b:g} {-h:g} Q {-b * .55:g} 0 {b:g} {h:g}'
    s = f'<path d="{d}" style="stroke:var(--cell);stroke-width:{w + 4}" class="tid"/><path d="{d}" style="stroke:{color};stroke-width:{w}" class="tid"/>'
    if tip: s += f'<path d="{d}" pathLength="100" style="stroke:{tip};stroke-width:{w};stroke-dasharray:30 100;stroke-dashoffset:-70" class="tid {tips}"/>'
    return s
def chrom(color, L, tipl=None, tipr=None, w=13):
    """A replicated chromosome: two sister chromatids."""
    g = w / 2 + .5
    return at(-g, 0, tid(color, L, -1, tipl, w=w)) + at(g, 0, tid(color, L, 1, tipr, w=w)) + C(0, 0, 4, 'cen')
def single(color, L, tip=None, w=13): return tid(color, L, -1, tip, w=w)
def cell(x, y, r, c='cell'): return C(x, y, r, c)
def legend(x, y): return R(x, y - 16, 18, 18, 'fm') + T(x + 26, y, 'From the mother', z=20) + R(x + 210, y - 16, 18, 18, 'fp') + T(x + 236, y, 'From the father', z=20)
def flower(x, y, r, col, col2=None, mid='#f2c230'):
    import math
    s = ''
    for k in range(5):
        a = math.radians(k * 72 - 90); s += f'<circle cx="{math.cos(a) * r * .55:.1f}" cy="{math.sin(a) * r * .55:.1f}" r="{r * .45:.1f}" fill="{(col2 if col2 and k % 2 else col)}" class="petal"/>'
    return at(x, y, s + f'<circle r="{r * .24:.1f}" fill="{mid}"/>')
def save(name, label, w, h, body, steps=0):
    ticks = '<g class="fragment tick"/>' * steps
    OUT.mkdir(exist_ok=True)
    (OUT / f'{name}.svg').write_text(f'<svg class="fig{" scene" if steps else ""}" data-drawn="{html.escape(label)}" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" aria-label="{html.escape(label)}">{body}{ticks}</svg>')

def wrap(x, y, s, n, c='', a='start', z=24, lh=None):
    import textwrap
    return lines(x, y, textwrap.wrap(s, n, break_long_words=False), c, a, z, lh)
