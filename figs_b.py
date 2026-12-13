from fig import *
import math
W = 1118
# ---- nondisjunction: one pair moves through two trees
def tree(x0, second):
    X1, X2 = (x0 + 130, x0 + 390), (x0 + 60, x0 + 200, x0 + 320, x0 + 460)
    top = x0 + 260; s = ''
    for a, kids in ((0, X2[:2]), (1, X2[2:])):
        s += line((top + (-40, 40)[a], 92), (X1[a], 152), c='th') + ''.join(line((X1[a], 250), (q, 320), c='th') for q in kids)
    bad = not second
    s += cell(top, 55, 54)
    s += ''.join(cell(q, 204, 52, 'cell bad' if bad else 'cell') for q in X1)
    s += ''.join(cell(q, 366, 46, 'cell bad' if (bad or k < 2) else 'cell') for k, q in enumerate(X2))
    # ghosts stay behind after the chromosomes move
    gh = at(top - 20, 55, chrom(MAT, 56, w=11)) + at(top + 20, 55, chrom(PAT, 56, w=11))
    g1 = at(X1[0] - 20, 204, chrom(MAT, 56, w=11)) + at(X1[0] + 20, 204, chrom(PAT, 56, w=11)) if bad else at(X1[0], 204, chrom(MAT, 56, w=11)) + at(X1[1], 204, chrom(PAT, 56, w=11))
    s += f'<g opacity=".3">{on(gh, 1)}{on(g1, 2)}</g>'
    g = 6
    def two(c, p0, p1, l, r): return move(tid(c, 56, -1, w=11), [(p0 - g, 55), (p1 - g, 204), (l, 366)]) + move(tid(c, 56, 1, w=11), [(p0 + g, 55), (p1 + g, 204), (r, 366)])
    if bad: s += two(MAT, top - 20, X1[0] - 20, X2[0] - 12, X2[1] - 12) + two(PAT, top + 20, X1[0] + 20, X2[0] + 12, X2[1] + 12)
    else: s += two(MAT, top - 20, X1[0], X2[0] - 12, X2[0] + 12) + two(PAT, top + 20, X1[1], X2[2], X2[3])
    names = ['n + 1', 'n + 1', 'n − 1', 'n − 1'] if bad else ['n + 1', 'n − 1', 'n', 'n']
    s += on(''.join(T(q, 444, t, 'b ' + ('' if t == 'n' else 'v'), 'middle') for q, t in zip(X2, names)), 2)
    return s + T(x0, 24, 'Error in', 'b', z=28) + T(x0, 58, 'meiosis II' if second else 'meiosis I', 'b v', z=28)
b = tree(0, False) + tree(598, True)
b += on(T(260, 492, 'Homologs did not separate', '', 'middle'), 1) + on(T(858, 492, 'Sister chromatids did not separate', '', 'middle'), 2)
save('nondisjunction', 'Nondisjunction in meiosis I and in meiosis II', W, 504, b, 2)

# ---- karyotype. Lengths and centromeres in millions of bases, from the human reference genome (hg19)
LEN = dict(zip([*range(1, 23), 'X', 'Y'], [249, 243, 198, 191, 181, 171, 159, 146, 141, 136, 135, 134, 115, 107, 103, 90, 81, 78, 59, 63, 48, 51, 155, 59]))
CEN = dict(zip([*range(1, 23), 'X', 'Y'], [125, 93, 91, 50, 48, 61, 60, 46, 49, 40, 54, 36, 18, 18, 19, 37, 24, 17, 27, 28, 13, 15, 61, 13]))
def kchrom(x, base, n):
    k = 84 / 249; p, q = CEN[n] * k, (LEN[n] - CEN[n]) * k
    return f'<rect x="{x - 6.5:g}" y="{base - p - q:.1f}" width="13" height="{p:.1f}" rx="5" class="kc"/><rect x="{x - 6.5:g}" y="{base - q:.1f}" width="13" height="{q:.1f}" rx="5" class="kc"/>'
def karyo(extra, sex):
    s = ''; spots = {}
    for r, row in enumerate(([1, 2, 3, 4, 5], [6, 7, 8, 9, 10, 11, 12], [13, 14, 15, 16, 17, 18], [19, 20, 21, 22, 'S'])):
        base = 92 + r * 124; step = 720 / len(row)
        for i, n in enumerate(row):
            x = step * (i + .5); spots[n] = (x, base)
            q = list(sex) if n == 'S' else [n] * (3 if n == extra else 2)
            s += pop(''.join(kchrom(x + (j - (len(q) - 1) / 2) * 20, base, m) for j, m in enumerate(q)), .02 * (r * 5 + i))
            s += T(x, base + 26, ' '.join(sex) if n == 'S' else str(n), '', 'middle', 20)
    return s, spots
s, sp = karyo(21, 'XY')
b = s; x, y = sp[21]
b += on(R(x - 46, y - 44, 92, 80, 'ring'), 2, 2)
x, y = sp['S']; b += on(R(x - 46, y - 64, 92, 100, 'ring'), 3)
for k, (h, t) in enumerate((('Count all', '47, so there is one more than 46.'), ('Check pairs 1 to 22', 'Three copies of 21: Down syndrome.'), ('Check the sex chromosomes', 'One X and one Y: male.'))):
    b += on(T(770, 60 + k * 140, f'{k + 1}  {h}', 'b') + wrap(797, 96 + k * 140, t, 24, 'v b' if k else ''), k + 1)
b += on(T(770, 480, '47,XY,+21', 'b', z=44), 3)
save('karyotype', 'Karyotype with three copies of chromosome 21', W, 500, b, 3)

# ---- births
D = [('Klinefelter, XXY', 650, 'boys'), ('Down, trisomy 21', 700, 'newborns'), ('Trisomy X, XXX', 1000, 'girls'), ('Turner, X', 2000, 'girls'), ('Edwards, trisomy 18', 5000, 'newborns'), ('Patau, trisomy 13', 16000, 'newborns')]
b = T(330, 22, 'Births for each 10,000', 'mu', z=20)
for k, (n, d, w) in enumerate(D):
    y = 42 + k * 70; v = 10000 / d; L = v * 34
    b += T(0, y + 34, n, 'b' if k == 1 else '') + R(330, y, L, 50, ('fv' if k == 1 else 'fi') + ' wide', f'style="--d:{k * .08:.2f}s"') + pop(T(344 + L, y + 34, f'1 in {d:,} {w}', 'v b' if k == 1 else ''), .4 + k * .08)
save('births', 'How often whole-chromosome changes occur', W, 460, b)

# ---- gene and allele
def locus(x, col, al): return at(x, 220, at(0, 0, f'<line x1="0" y1="-170" x2="0" y2="170" class="tid" style="stroke:{col};stroke-width:44"/>') + R(-34, -70, 68, 44, 'box') + T(0, -39, al, 'b', 'middle', 28))
b = pop(locus(90, MAT, 'P')) + pop(locus(280, PAT, 'p'), .15) + T(90, 440, 'From the mother', 'mat', 'middle', 20) + T(280, 440, 'From the father', 'pat', 'middle', 20)
b += pop(line((340, 172), (420, 172), c='lv') + T(436, 160, 'One gene', 'b v', z=28) + T(436, 194, 'A place on the chromosome: flower color'), .3)
b += frag(T(436, 254, 'Two alleles', 'b', z=28) + T(436, 288, 'Versions of the gene: P is purple, p is white'))
b += frag(T(436, 348, 'Genotype', 'b', z=28) + T(436, 382, '{m:P}{p:p}, heterozygous') + T(790, 348, 'Phenotype', 'b', z=28) + T(790, 382, 'Purple') + flower(1040, 348, 62, '#8e44ad'))
save('allele', 'One gene with two alleles', W, 460, b)

# ---- one gene: Punnett square
PU, WH = '#8e44ad', '#ffffff'
def square(x, y, u, top, side, cells, ca='mat', cb='pat'):
    s = ''
    for i, t in enumerate(top): s += pop(T(x + u * (i + .5), y - 18, t, ca, 'middle', 28), .1)
    for j, t in enumerate(side): s += pop(T(x - 30, y + u * (j + .5) + 10, t, cb, 'middle', 28), .2)
    n = len(top)
    for j in range(n):
        for i in range(n): s += pop(R(x + u * i, y + u * j, u, u, 'box') + cells(i, j, x + u * (i + .5), y + u * (j + .5)), .3 + .09 * (i + j))
    return s
def c1(i, j, x, y):
    a, c = 'Pp'[i], 'Pp'[j]; return flower(x, y - 22, 60, WH if a == c == 'p' else PU) + T(x, y + 74, f'{{m:{a}}}{{p:{c}}}' if a <= c else f'{{p:{c}}}{{m:{a}}}', '', 'middle', 28)
b = T(290, 12, 'Mother {m:Pp}', 'b', 'middle') + f'<g transform="translate(24 290) rotate(-90)">{T(0, 0, "Father {p:Pp}", "b", "middle")}</g>' + square(90, 76, 200, 'Pp', 'Pp', c1)
b += frag(T(590, 130, 'Segregation', 'b', z=28) + T(590, 166, 'Each gamete gets one of the two alleles.'))
b += frag(T(590, 246, 'Genotypes', 'b', z=28) + T(590, 296, '1 PP : 2 Pp : 1 pp', 'b', z=44))
b += frag(T(590, 376, 'Phenotypes', 'b', z=28) + T(590, 426, '3 purple : 1 white', 'b v', z=44))
save('mono', 'Punnett square for Pp and Pp', W, 480, b)

# ---- two genes
YE, GR = '#f2c230', '#6aa84f'
def pea(x, y, r, yellow, rnd):
    if rnd: return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{YE if yellow else GR}" class="pea"/>'
    pts = ' '.join(f'{x + r * (1.08 if k % 2 else .78) * math.cos(k * math.pi / 7):.1f},{y + r * (1.08 if k % 2 else .78) * math.sin(k * math.pi / 7):.1f}' for k in range(14))
    return f'<polygon points="{pts}" fill="{YE if yellow else GR}" class="pea" stroke-linejoin="round"/>'
Ga = ['YR', 'Yr', 'yR', 'yr']
def c2(i, j, x, y): g = Ga[i] + Ga[j]; return pea(x, y, 30, 'Y' in g, 'R' in g)
b = square(90, 44, 108, Ga, Ga, c2)
for k, (n, yl, rd, t) in enumerate(((9, 1, 1, 'yellow, round'), (3, 1, 0, 'yellow, wrinkled'), (3, 0, 1, 'green, round'), (1, 0, 0, 'green, wrinkled'))):
    y = 78 + k * 74; b += frag(T(640, y + 14, str(n), 'b v', 'end', 44) + pea(690, y, 26, yl, rd) + T(740, y + 8, t))
b += frag(T(590, 400, 'Independent assortment', 'b', z=28) + T(590, 436, 'The two genes are on different chromosomes.'))
save('di', 'Punnett square for YyRr and YyRr', W, 480, b)

# ---- chi-square
rows = [('Yellow, round', 315, 312.75), ('Green, round', 108, 104.25), ('Yellow, wrinkled', 101, 104.25), ('Green, wrinkled', 32, 34.75)]
cols = (560, 780, 1110)
b = T(0, 28, 'Seeds', 'mu', z=20) + ''.join(T(x, 28, t, 'mu', 'end', 20) for x, t in zip(cols, ('Observed (o)', 'Expected (e)', '(o − e)^2^ / e'))) + line((0, 44), (W, 44)); tot = 0
for k, (n, o, e) in enumerate(rows):
    y = 92 + k * 64; v = (o - e) ** 2 / e; tot += v
    b += pop(pea(24, y - 8, 20, 'Yellow' in n, 'round' in n) + T(64, y, n) + T(cols[0], y, str(o), 'mono', 'end') + T(cols[1], y, f'{e:.2f}', 'mono', 'end') + line((0, y + 22), (W, y + 22), c='th'), k * .1) + frag(T(cols[2], y, f'{v:.2f}', 'mono', 'end'))
assert round(tot, 2) == .47, tot
b += frag(T(0, 370, 'Total', 'b', z=28) + T(cols[0], 370, '556', 'b', 'end', 28) + T(cols[1], 370, '556', 'b', 'end', 28) + T(cols[2], 370, 'χ^2^ = 0.47', 'b v', 'end', 44))
b += T(0, 440, 'Null hypothesis: the true ratio is 9 : 3 : 3 : 1, and the differences come from chance.')
save('chi', 'Chi-square for the peas of Mendel', W, 460, b)
f = lambda x: math.sqrt(x) * math.exp(-x / 2) / math.sqrt(2 * math.pi)
X = lambda v: 20 + v * 88; Y = lambda p: 350 - p * 1150
cur = [(v / 20, f(v / 20)) for v in range(0, 241)]
b = P('M' + ' L'.join(f'{X(v):.1f} {Y(p):.1f}' for v, p in cur if v >= 7.81 or abs(v - 7.8) < .01) + f' L{X(12):.1f} 350 L{X(7.8):.1f} 350 Z', 'fr')
b += P('M' + ' L'.join(f'{X(v):.1f} {Y(p):.1f}' for v, p in cur), 'ln draw', 'pathLength="1"') + line((20, 350), (1090, 350)) + ''.join(T(X(v), 380, str(v), 'mu', 'middle', 20) for v in (0, 2, 4, 6, 8, 10, 12))
b += pop(line((X(7.81), 350), (X(7.81), 180), c='ln dash') + T(X(7.81) + 14, 196, 'Critical value 7.81', 'b') + T(X(7.81) + 14, 230, 'p = 0.05, 4 − 1 = 3 degrees') + T(X(7.81) + 14, 260, 'of freedom'), .6)
b += frag(line((X(.47), 350), (X(.47), 52), c='lv') + C(X(.47), 350, 11, 'fv') + T(X(.47) + 16, 40, 'χ^2^ = 0.47', 'b v', z=44))
b += frag(T(20, 440, 'Below the critical value:', 'b') + T(330, 440, 'do not reject the null hypothesis. The data fit.', 'v b')) + frag(T(20, 480, 'Above the critical value:', 'b') + T(330, 480, 'reject it. Look for a different pattern, such as linked genes.'))
save('chi2', 'Chi-square curve with 3 degrees of freedom', W, 496, b)
