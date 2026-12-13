from fig import *
from figs_b import square
import math
W = 1118
RED, PINK, WH, PU = '#c92a2a', '#f3a3ad', '#ffffff', '#8e44ad'
# ---- three kinds of dominance
b = ''
for k, (n, p1, p2, f1, f2, r, t) in enumerate((('Complete', (PU,), (WH,), (PU,), [(PU,)] * 3 + [(WH,)], '3 : 1', 'One allele hides the other.'),
        ('Incomplete', (RED,), (WH,), (PINK,), [(RED,), (PINK,), (PINK,), (WH,)], '1 : 2 : 1', 'The heterozygote is a blend.'),
        ('Codominant', (RED,), (WH,), (RED, WH), [(RED,), (RED, WH), (RED, WH), (WH,)], '1 : 2 : 1', 'Both alleles show.'))):
    x = k * 392; m = x + 167
    fl = lambda a, y, r, c: flower(a, y, r, *c)
    b += pop(T(m, 26, n, 'b', 'middle', 28) + fl(m - 70, 92, 42, p1) + T(m, 100, '×', 'b', 'middle', 28) + fl(m + 70, 92, 42, p2), k * .12)
    b += frag(arrow(m, 140, m, 172) + fl(m, 232, 54, f1) + T(x + 20, 240, 'F1', 'mu', z=20)) if k == 0 else ''
    if k: b += f'<g class="fragment" data-fragment-index="0">{arrow(m, 140, m, 172) + fl(m, 232, 54, f1) + T(x + 20, 240, "F1", "mu", z=20)}</g>'
    q = arrow(m, 292, m, 324) + ''.join(fl(m - 102 + 68 * i, 366, 32, c) for i, c in enumerate(f2)) + T(m, 450, r, 'b v', 'middle', 44) + T(m, 490, t, '', 'middle')
    b += f'<g class="fragment" data-fragment-index="1">{q}</g>'
b = b.replace('<g class="fragment "><path', '<g class="fragment" data-fragment-index="0"><path')
save('dominance', 'Complete dominance, incomplete dominance and codominance', W, 500, b)

# ---- ABO
def anti(x, y, kind):
    tip = (lambda u, v: f'<path d="M{u - 9} {v} L{u} {v + 13} L{u + 9} {v}" class="ln"/>') if kind == 'A' else (lambda u, v: f'<path d="M{u - 9} {v} A9 9 0 0 0 {u + 9} {v}" class="ln"/>')
    return at(x, y, P('M0 34 L0 8 M0 8 L-15 -8 M0 8 L15 -8', 'ln') + tip(-19, -20) + tip(19, -20))
def rbc(x, y, ag):
    s = C(x, y, 44, 'cell')
    for k in range(8):
        a = k * math.pi / 4; kind = ag[k % len(ag)] if ag else None; u, v = x + 56 * math.cos(a), y + 56 * math.sin(a)
        if kind: s += at(u, v, f'<path d="M-10 9 L0 -10 L10 9 Z" class="fv"/>' if kind == 'A' else '<circle r="10" class="fi"/>', math.degrees(a) + 90)
    return s
b = ''.join(T(0, y, t, 'mu', z=20) for y, t in ((82, 'Genotype'), (186, 'Antigens on the red cell'), (330, 'Antibodies in plasma'), (452, 'Can receive red cells from')))
for k, (t, g, ag, an, rec) in enumerate((('A', 'I^A^I^A^, I^A^i', 'A', 'B', 'A, O'), ('B', 'I^B^I^B^, I^B^i', 'B', 'A', 'B, O'), ('AB', 'I^A^I^B^', 'AB', '', 'All four'), ('O', 'ii', '', 'AB', 'Only O'))):
    x = 390 + k * 205
    s = T(x, 36, t, 'b v' if t == 'O' else 'b', 'middle', 44) + T(x, 82, g, '', 'middle') + rbc(x, 180, ag)
    s += ''.join(anti(x + (j - (len(an) - 1) / 2) * 74, 306, c) for j, c in enumerate(an)) + T(x, 380, ' and '.join('anti-' + c for c in an) if len(an) < 2 else 'anti-A, anti-B', '', 'middle') if an else T(x, 380, 'None', '', 'middle')
    b += pop(s, k * .12) + frag(T(x, 452, rec, 'b', 'middle')).replace('fragment ', 'fragment', 1).replace('class="fragment"', 'class="fragment" data-fragment-index="0"')
b += ''.join(line((0, y), (W, y), c='th') for y in (102, 262, 406))
save('abo', 'The four ABO blood types', W, 470, b)

def c3(i, j, x, y):
    g = [['I^A^I^B^', 'I^B^i'], ['I^A^i', 'ii']][j][i]; t = [['AB', 'B'], ['A', 'O']][j][i]
    return T(x, y + 6, t, 'b v', 'middle', 44) + T(x, y + 50, g, '', 'middle')
b = T(290, 12, 'Mother, type A: I^A^i', 'b', 'middle') + f'<g transform="translate(24 290) rotate(-90)">{T(0, 0, "Father, type B: I^B^i", "b", "middle")}</g>'
b += square(90, 76, 200, ['I^A^', 'i'], ['I^B^', 'i'], c3)
for k, (h, t) in enumerate((('Multiple alleles', 'The population has three: I^A^, I^B^ and i.'), ('Codominance', 'I^A^ and I^B^ both make their antigen.'), ('Simple dominance', 'I^A^ and I^B^ each hide i.'))):
    b += frag(T(590, 130 + k * 120, h, 'b', z=28) + T(590, 168 + k * 120, t))
save('abocross', 'Punnett square for blood types', W, 480, b)

# ---- one to many, one on one, many to one
def node(x, y, s, c='box', w=108, tc='b'): return R(x - w / 2, y - 27, w, 54, c) + T(x, y + 9, s, tc, 'middle')
b = ''
for k, (h, d, e) in enumerate((('Pleiotropy', 'One gene has many effects.', 'HBB in sickle cell disease'), ('Epistasis', 'One gene hides another.', 'Coat color in Labradors'), ('Polygenic', 'Many genes add to one trait.', 'Height and skin color'))):
    x = k * 392
    if k == 0:
        s = node(x + 62, 180, 'HBB', 'fv', tc='b w') + ''.join(arrow(x + 120, 180, x + 158, 70 + j * 74) + R(x + 162, 43 + j * 74, 172, 54, 'ft') + T(x + 248, 78 + j * 74, t, '', 'middle') for j, t in enumerate(('Anemia', 'Pain', 'Infections', 'Organ harm')))
    elif k == 1:
        s = node(x + 62, 110, 'B or b') + arrow(x + 120, 110, x + 214, 110) + R(x + 218, 83, 116, 54, 'ft') + T(x + 276, 118, 'Color', '', 'middle') + node(x + 166, 250, 'ee', 'fv', tc='b w') + line((x + 166, 220), (x + 166, 128), c='lv') + line((x + 148, 126), (x + 184, 126), c='lv')
    else:
        s = ''.join(node(x + 62, 70 + j * 110, t) + arrow(x + 120, 70 + j * 110, x + 202, 164 + j * 16) for j, t in enumerate(('A, a', 'B, b', 'C, c'))) + R(x + 206, 153, 128, 54, 'fv') + T(x + 270, 188, 'Trait', 'b w', 'middle')
    g = s + T(x, 378, h, 'b', z=28) + T(x, 414, d) + T(x, 448, e, 'mu', z=20)
    b += pop(g) if k == 0 else frag(g)
save('maps', 'Pleiotropy, epistasis and polygenic inheritance', W, 460, b)

# ---- epistasis
BK, CH, YL = '#2b2522', '#7b4a2b', '#e9cf8f'
Gb = ['BE', 'Be', 'bE', 'be']
def dog(x, y, c): return at(x, y, f'<path d="M-30 -16 Q -38 16 -22 18 L -18 -10 Z M30 -16 Q 38 16 22 18 L 18 -10 Z" fill="{c}" class="petal"/><ellipse rx="24" ry="26" fill="{c}" class="petal"/><ellipse cy="12" rx="13" ry="10" fill="{c}" class="petal"/><circle cx="-9" cy="-5" r="3" fill="#fff"/><circle cx="9" cy="-5" r="3" fill="#fff"/><ellipse cy="7" rx="5" ry="3.5" fill="#111" stroke="#fff" stroke-width="1"/>')
def col(g): return YL if 'E' not in g else BK if 'B' in g else CH
b = square(90, 44, 108, Gb, Gb, lambda i, j, x, y: dog(x, y, col(Gb[i] + Gb[j])))
for k, (n, c, t, u) in enumerate(((9, BK, 'black', 'B and E'), (3, CH, 'chocolate', 'bb and E'), (4, YL, 'yellow', 'ee, so B or b cannot show'))):
    y = 92 + k * 92; b += frag(T(640, y + 14, str(n), 'b v', 'end', 44) + dog(692, y, c) + T(744, y - 4, t, 'b') + T(744, y + 26, u))
b += frag(T(590, 400, '9 : 3 : 4 is a changed 9 : 3 : 3 : 1', 'b', z=28) + T(590, 436, 'E puts the pigment in the fur.'))
save('epistasis', 'Epistasis in the coat color of Labradors', W, 480, b)

# ---- data names the pattern
rows = [('3 : 1 in F2', 'One gene, complete dominance'), ('9 : 3 : 3 : 1 in F2', 'Two genes, independent'), ('1 : 2 : 1, and a middle or mixed phenotype', 'Incomplete dominance or codominance'),
        ('Sons and daughters differ', 'Sex-linked gene'), ('Two parental types much more than 50%', 'Linked genes'), ('All children are like the mother', 'Mitochondrial or chloroplast gene')]
b = T(0, 26, 'The offspring show', 'b', z=28) + T(620, 26, 'The pattern is', 'b v', z=28) + line((0, 44), (W, 44))
for k, (a, c) in enumerate(rows):
    y = 88 + k * 70; b += T(0, y, a) + line((0, y + 26), (W, y + 26), c='th') + frag(arrow(530, y - 8, 596, y - 8) + T(620, y, c, 'b'))
save('patterns', 'Offspring data and the pattern of inheritance', W, 480, b)

# ---- pedigrees
def sym(x, y, sex, aff, c='', g='', r=26, dot=False):
    f = 'fi' if aff else 'fw'; st = 'style="stroke:var(--ink);stroke-width:3"'
    s = R(x - r, y - r, 2 * r, 2 * r, f, st) if sex == 'm' else C(x, y, r, f, st)
    return s
def fam(p1, p2, kids, y1, y2):
    (xa, xb), m = (p1, p2), (p1 + p2) / 2
    s = line((xa, y1), (xb, y1)) + line((m, y1), (m, (y1 + y2) / 2))
    if len(kids) > 1: s += line((min(kids + [m]), (y1 + y2) / 2), (max(kids + [m]), (y1 + y2) / 2))
    return s + ''.join(line((k, (y1 + y2) / 2), (k, y2)) for k in kids)
def ped(x, title, rule, par, kids, ring, gp, gk, d):
    xs = [x + 60 + k * 120 for k in range(4)]; s = T(x, 28, title, 'b v', z=28) + fam(x + 160, x + 320, xs, 120, 280)
    s += ''.join(sym(u, 120, sx, a) for u, (sx, a) in zip((x + 160, x + 320), par)) + ''.join(sym(u, 280, sx, a) for u, (sx, a) in zip(xs, kids))
    s += frag(''.join(C(xs[k], 280, 42, 'ring') for k in ring) + wrap(x, 400, rule, 36))
    return pop(s, d) + frag(''.join(T(u, 78, g, 'b', 'middle') for u, g in zip((x + 160, x + 320), gp)) + ''.join(T(u, 348, g, 'b', 'middle') for u, g in zip(xs, gk)))
b = ped(0, 'Recessive', 'Two unaffected parents have an affected child. Both are carriers.', [('m', 0), ('f', 0)], [('f', 0), ('m', 1), ('m', 0), ('f', 0)], [1], ('Aa', 'Aa'), ('A_', 'aa', 'A_', 'A_'), 0)
b += ped(630, 'Dominant', 'Two affected parents have an unaffected child. Both are heterozygous.', [('m', 1), ('f', 1)], [('m', 1), ('f', 1), ('f', 0), ('m', 1)], [2], ('Aa', 'Aa'), ('A_', 'A_', 'aa', 'A_'), .15)
b += T(0, 490, 'Square: male. Circle: female. Solid: affected.', 'mu', z=20)
save('pedigree', 'Pedigrees for a recessive and a dominant allele', W, 496, b)
b = ''
y1, y2, y3 = 70, 230, 390
I = [(200, 'm', 0, 'X^B^Y'), (340, 'f', 0, 'X^B^X^b^')]
II = [(60, 'f', 0, 'X^B^X^B^'), (190, 'm', 1, 'X^b^Y'), (330, 'f', 0, 'X^B^X^b^'), (470, 'm', 0, 'X^B^Y')]
III = [(270, 'm', 1, 'X^b^Y'), (400, 'f', 0, 'X^B^X^?^'), (530, 'm', 0, 'X^B^Y')]
b += fam(200, 340, [60, 190, 330], y1, y2) + fam(330, 470, [270, 400, 530], y2, y3)
b += ''.join(sym(x, y, s, a) for y, G in ((y1, I), (y2, II), (y3, III)) for x, s, a, _ in G)
steps = [('Unaffected parents, affected son', 'The allele is recessive.', C(190, y2, 42, 'ring') + C(270, y3, 42, 'ring')), ('Only sons are affected', 'The gene is probably on the X.', ''), ('Each affected son has a carrier mother', 'The father gives him the Y.', C(340, y1, 42, 'ring') + C(330, y2, 42, 'ring'))]
for k, (h, t, e) in enumerate(steps): b += frag(T(640, 80 + k * 110, f'{k + 1}  {h}', 'b') + T(667, 114 + k * 110, t, 'v b') + e)
b += frag(''.join(T(x, y + 66, g, '', 'middle', 20) for y, G in ((y1, I), (y2, II), (y3, III)) for x, _, _, g in G) + T(640, 420, 'B: normal. b: color blind.'))
save('xpedigree', 'Pedigree for an X-linked recessive allele', W, 460, b)
def c4(i, j, x, y):
    g = [['X^B^X^B^', 'X^B^X^b^'], ['X^B^Y', 'X^b^Y']][j][i]; t = [['Daughter', 'Carrier daughter'], ['Son', 'Color-blind son']][j][i]
    return T(x, y, g, 'b' + (' v' if i and j else ''), 'middle', 44) + T(x, y + 44, t, 'v b' if i and j else '', 'middle', 20)
b = T(290, 12, 'Carrier mother X^B^X^b^', 'b', 'middle') + f'<g transform="translate(24 290) rotate(-90)">{T(0, 0, "Father X^B^Y", "b", "middle")}</g>' + square(90, 76, 200, ['X^B^', 'X^b^'], ['X^B^', 'Y'], c4)
b += frag(T(590, 130, 'Each son: 1/2', 'b v', z=44) + T(590, 168, 'He has one X, so one allele is sufficient.'))
b += frag(T(590, 260, 'Each child: 1/4', 'b', z=44) + T(590, 298, 'Read the question: “a son” or “a child”?'))
b += frag(T(590, 380, 'Males are affected more often', 'b', z=28) + T(590, 416, 'A female needs two recessive alleles.'))
save('xcross', 'Cross of a carrier mother and an unaffected father', W, 480, b)

# ---- linkage
D = [('Gray, normal', 965, 1), ('Black, vestigial', 944, 1), ('Gray, vestigial', 206, 0), ('Black, normal', 185, 0)]
b = ''; base = 380; u = 330 / 965
for k, (n, v, p) in enumerate(D):
    x = 20 + k * 175
    b += R(x, base - v * u, 130, v * u, ('fi' if p else 'fv') + ' up', f'style="--d:{k * .1:.1f}s"') + T(x + 65, base - v * u - 12, str(v), 'b' + ('' if p else ' v'), 'middle', 28) + T(x + 65, base + 30, n, '', 'middle', 20)
b += line((0, base), (700, base)) + T(172, base + 66, 'Parental: 83%', 'b', 'middle') + T(522, base + 66, 'Recombinant: 17%', 'b v', 'middle')
b += frag(line((0, base - 575 * u), (700, base - 575 * u), c='ln dash') + T(690, base - 575 * u - 12, 'Expected 575', 'b', 'end'))
b += frag(T(760, 80, 'Reject 1 : 1 : 1 : 1', 'b', z=28) + T(760, 118, 'χ^2^ = 1,003, above 7.81'))
b += frag(T(760, 198, 'Linked', 'b', z=28) + wrap(760, 236, 'The two genes are on one chromosome, so they move together.', 28))
b += frag(T(760, 366, 'Crossing over', 'b v', z=28) + wrap(760, 404, 'It separates them in 17% of the gametes.', 28))
save('linkage', 'Offspring of the testcross of Morgan', W, 450, b)
x0, k = 120, 878 / 18.5
xb, xc, xv = x0, x0 + 9 * k, x0 + 18.5 * k
b = pop(f'<line x1="60" y1="280" x2="1058" y2="280" class="tid" style="stroke:var(--brand);stroke-width:36"/>')
for x, s, t in ((xb, 'b', 'body color'), (xc, 'cn', 'eye color'), (xv, 'vg', 'wing size')): b += pop(R(x - 7, 258, 14, 44, 'fw') + T(x, 340, s, 'b', 'middle', 28) + T(x, 370, t, 'mu', 'middle', 20), .3)
def span(x1, x2, y, t, c='ln', tc='b'): return line((x1, y - 10), (x1, y + 10), c=c) + line((x2, y - 10), (x2, y + 10), c=c) + line((x1, y), (x2, y), c=c) + T((x1 + x2) / 2, y - 14, t, tc, 'middle', 28)
b += frag(span(xb, xc, 220, '9')) + frag(span(xc, xv, 220, '9.5')) + frag(span(xb, xv, 150, '17', 'lv', 'b v') + T(xv + 10, 128, '', ''))
b += T(0, 30, 'Map distance = recombinants / all offspring × 100', 'b', z=28) + T(0, 70, '391 / 2,300 × 100 = 17 map units between b and vg')
b += frag(T(0, 428, '9 + 9.5 is more than 17.', 'b') + T(320, 428, 'Two crossovers between b and vg restore the parental') + T(320, 460, 'combination, so the count for the long distance is too low.'))
save('map', 'Map of three genes on a chromosome of the fruit fly', W, 470, b)

# ---- many genes
V = [1, 6, 15, 20, 15, 6, 1]; b = ''
for k, v in enumerate(V):
    x = 10 + k * 100; h = v * 16
    b += f'<g class="up" style="--d:{abs(k - 3) * .08:.2f}s"><rect x="{x}" y="{380 - h}" width="88" height="{h}" style="fill:color-mix(in srgb, var(--second) {15 + k * 14}%, #fff);stroke:var(--ink);stroke-width:2"/></g>' + T(x + 44, 380 - h - 10, str(v), 'b', 'middle') + T(x + 44, 410, str(k), '', 'middle')
b += line((0, 380), (710, 380)) + T(355, 446, 'Number of dominant alleles', '', 'middle') + T(0, 24, 'Children of 64', 'mu', z=20)
b += T(770, 90, 'AaBbCc × AaBbCc', 'b', z=28) + wrap(770, 128, 'Three genes, and each dominant allele adds the same amount.', 27)
b += frag(T(770, 250, 'No separate classes', 'b v', z=28) + wrap(770, 288, 'The phenotypes make a smooth range, not a Mendelian ratio.', 27))
b += frag(T(770, 406, 'And the environment', 'b', z=28) + T(770, 442, 'Examples: height, weight'))
save('polygenic', 'Three genes that add to one trait', W, 456, b)

# ---- organelles
def mito(x, y, c): return at(x, y, f'<ellipse rx="17" ry="10" fill="{c}" stroke="var(--ink)" stroke-width="2"/><path d="M-10 0 l4 -5 l4 10 l4 -10 l4 10 l4 -6" fill="none" stroke="#fff" stroke-width="2"/>')
def person(x, y, sex, c, aff): return sym(x, y, sex, aff) if 0 else (R(x - 30, y - 30, 60, 60, 'fw', 'style="stroke:var(--ink);stroke-width:3"') if sex == 'm' else C(x, y, 32, 'fw', 'style="stroke:var(--ink);stroke-width:3"')) + (mito(x, y, c))
b = ''
for k, (h, cm, cf, t) in enumerate((('The mother is affected', 'var(--second)', '#8a8699', 'All children get the allele'), ('The father is affected', '#8a8699', 'var(--second)', 'No child gets the allele'))):
    x = k * 620; xs = [x + 60 + j * 120 for j in range(4)]
    b += pop(T(x, 28, h, 'b', z=28) + fam(x + 160, x + 320, xs, 110, 270) + person(x + 160, 110, 'f', cm, 0) + person(x + 320, 110, 'm', cf, 0), k * .15)
    b += ''.join((R(u - 30, 240, 60, 60, 'fw', 'style="stroke:var(--ink);stroke-width:3"') if j % 2 else C(u, 270, 32, 'fw', 'style="stroke:var(--ink);stroke-width:3"')) for j, u in enumerate(xs))
    b += ''.join(move(mito(0, 0, cm), [(x + 160, 110), (u, 270)]) for u in xs) + on(T(x, 350, t, 'b v' if k == 0 else 'b'), 1)
b += on(T(0, 420, 'Animals', 'b', z=28) + T(160, 420, 'The egg gives the mitochondria. The sperm usually gives none.') + T(0, 466, 'Plants', 'b', z=28) + T(160, 466, 'The ovule gives mitochondria and chloroplasts. Pollen usually gives none.'), 2)
save('organelle', 'Mitochondria go from the mother to all children', W, 480, b, 2)

# ---- environment
PKH, PUH, BLH = '#e58aa8', '#a07bc9', '#5b7fd1'
def head(x, y, c):
    import random; r = random.Random(4); s = line((x, y + 60), (x, y + 190), c='ln') + f'<path d="M{x} {y + 150} q 50 -50 90 -20 q -40 45 -90 20 M{x} {y + 170} q -50 -50 -90 -20 q 40 45 90 20" fill="#6aa84f" class="petal"/>'
    for k in range(64):
        a, d = r.random() * 6.28, 78 * math.sqrt(r.random()); u, v = x + d * math.cos(a), y + d * .85 * math.sin(a)
        s += f'<g transform="translate({u:.0f} {v:.0f}) rotate({r.random() * 90:.0f})">' + ''.join(f'<circle cx="{p}" cy="{q}" r="9" fill="{c}" stroke="#fff" stroke-width="1.5"/>' for p, q in ((-7, -7), (7, -7), (-7, 7), (7, 7))) + '<circle r="3" fill="#fff"/></g>'
    return s
b = ''
for k, (ph, c, n, t) in enumerate((('5.5 or less', BLH, 'Blue', 'Much aluminum is available'), ('about 6', PUH, 'Purple or mixed', 'Some aluminum is available'), ('6.5 or more', PKH, 'Pink', 'Little aluminum is available'))):
    x = 180 + k * 380; g = head(x, 110, c) + R(x - 170, 300, 340, 40, 'fr') + T(x, 328, f'Soil pH {ph}', 'b', 'middle') + T(x, 384, n, 'b v', 'middle', 28) + T(x, 418, t, '', 'middle')
    b += pop(g) if k == 0 else frag(g)
b += frag(T(W / 2, 474, 'One genotype, three phenotypes. The soil changes the color, not the gene.', 'b', 'middle'))
save('plasticity', 'One hydrangea genotype in three soils', W, 486, b)

# ---- disorders
rows = [('Two recessive alleles', 'Cystic fibrosis, sickle cell disease, Tay-Sachs', '1/4 from two carriers'), ('One dominant allele', 'Huntington disease', '1/2 from one affected parent'), ('One recessive allele on the X', 'Hemophilia A, Duchenne muscular dystrophy', '1/2 of sons of a carrier'),
        ('A mitochondrial gene', 'Leber optic neuropathy', 'All children of the mother'), ('Nondisjunction', 'Down, Turner and Klinefelter syndromes', 'Extra or missing chromosome')]
b = ''.join(T(x, 26, t, 'b', z=28) for x, t in ((0, 'Cause'), (370, 'Disorder'), (760, 'Chance'))) + line((0, 44), (W, 44))
for k, (a, d, c) in enumerate(rows):
    y = 92 + k * 80; b += pop(T(0, y + 4, a, 'b' + (' v' if k == 4 else '')) + wrap(370, y - 8 if len(d) > 30 else y + 4, d, 28) + wrap(760, y + 4, c, 40) + line((0, y + 40), (W, y + 40), c='th'), k * .1)
save('disorders', 'Causes of human genetic disorders', W, 460, b)
