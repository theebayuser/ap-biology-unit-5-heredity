from fig import *
import math
W = 1118
# ---- cover: two homologs exchange parts, again and again
def strand(col, L, side, tip): return tid(col, L, side, w=34).replace('var(--cell)', 'var(--ground)') + f'<g class="swap">{tid(col, L, side, tip, w=34).split("/>")[2]}/></g>'
def big(col, tip, flip):
    a, b = (tid(col, 330, -1, w=34), strand(col, 330, 1, tip)) if not flip else (strand(col, 330, -1, tip), tid(col, 330, 1, w=34))
    return at(-18, 0, a) + at(18, 0, b) + C(0, 0, 8, 'cen')
save('cover', 'A pair of chromosomes that exchanges parts', 420, 420, f'<g class="homL">{at(130, 210, big(MAT, PAT, False))}</g><g class="homR">{at(290, 210, big(PAT, MAT, True))}</g>')

# ---- meiosis halves the number
def set2(x, y, c1, c2, k=1): return at(x, y, at(-30, 0, single(c1, 70)) + at(-10, 0, single(c2, 70)) + at(14, 6, single(c1, 42)) + at(34, 6, single(c2, 42)), k=k)
def set1(x, y, c): return at(x, y, at(-12, 0, single(c, 70)) + at(14, 6, single(c, 42)))
b = ''
for y, c, n, g in ((115, MAT, 'Mother', 'Egg'), (385, PAT, 'Father', 'Sperm')):
    b += pop(cell(110, y, 84) + set2(108, y, c, c) + T(110, y + 116, n + ', 2n = 46', 'b', 'middle'))
    b += pop(arrow(212, y, 418, y) + T(310, y - 16, 'Meiosis', '', 'middle'), .25)
    b += pop(cell(500, y, 64) + set1(500, y, c) + T(500, y + 96, g + ', n = 23', 'b', 'middle'), .45)
b += pop(arrow(582, 130, 798, 218) + arrow(582, 370, 798, 282) + T(716, 257, 'Fertilization', '', 'middle'), .65)
b += pop(cell(920, 250, 108) + set2(918, 248, MAT, PAT, 1.15) + T(920, 396, 'Zygote, 2n = 46', 'b v', 'middle') + legend(690, 490).replace('From the', 'From the'), .85)
save('halving', 'Meiosis halves the number and fertilization restores it', W, 510, b)

# ---- the stages, one step for each
G = 7
def rot(x, y, r, dx): a = math.radians(r); return (x + dx * math.cos(a), y + dx * math.sin(a), r)
def tidon(col, L, side, tip=None):
    s = tid(col, L, side)
    if tip: s += on(tid(col, L, side, tip).split('/>')[2] + '/>', 2)
    return s
def both(ps): return [rot(*p, -G) for p in ps], [rot(*p, G) for p in ps]
def chromo(col, L, ps, down, tipl=None, tipr=None):
    """ps: places of the full chromosome for steps 0 to 6. down: (place up, place down) for step 7, then the same for step 8."""
    l, r = both(ps); (u7, d7), (u8, d8) = down
    l[0] = ps[0]; r[0] = (*ps[0], 0)
    return move(tidon(col, L, -1, tipl), l + [u7, u8]) + move(tidon(col, L, 1, tipr), r + [d7, d8])
cells = ''
for cx, cy in ((185, 100), (185, 310), (555, 100), (555, 310)):
    cells += move(C(0, 0, 100, 'cell'), [(370, 205, 0, 1.95)] * 5 + [(cx, 205, 0, 1.55)] * 3 + [(cx, cy, 0, .97)])
sp = ''.join(line((px, 205), (cx, cy), c='th') for px, cx in ((185, 342), (555, 398)) for cy in (135, 285))
sp += line((370, 25), (370, 385), c='th dash')
sp2 = ''.join(line((x, 60), (c, 198), c='th') + line((x, 350), (c, 212), c='th') for x, cs in ((185, (145, 255)), (555, (515, 625))) for c in cs)
M1 = chromo(MAT, 120, [(300, 140, -20)] * 2 + [(303, 200, 0), (349, 135, 0), (258, 140, 0), (155, 185, -12), (145, 205, 90)], (((145, 130, 90), (145, 280, 90)), ((158, 100, 0), (158, 310, 0))), tipr=PAT)
P1 = chromo(PAT, 120, [(455, 265, 25)] * 2 + [(337, 200, 0), (391, 135, 0), (482, 140, 0), (530, 185, 10), (515, 205, 90)], (((515, 130, 90), (515, 280, 90)), ((528, 100, 0), (528, 310, 0))), tipl=MAT)
P2 = chromo(PAT, 70, [(440, 125, -35)] * 2 + [(462, 205, 0), (349, 285, 0), (258, 285, 0), (225, 240, 20), (255, 205, 90)], (((255, 130, 90), (255, 280, 90)), ((218, 104, 0), (218, 314, 0))))
M2 = chromo(MAT, 70, [(300, 290, 30)] * 2 + [(428, 205, 0), (391, 285, 0), (482, 285, 0), (600, 240, -20), (625, 205, 90)], (((625, 130, 90), (625, 280, 90)), ((588, 104, 0), (588, 314, 0))))
S = [('G1', 'Two pairs, so 2n = 4. Each chromosome is one DNA molecule.', 4, 4), ('S phase', 'Each chromosome is copied. The copies are sister chromatids.', 4, 8),
     ('Prophase I', 'Homologs pair up. Nonsister chromatids exchange parts.', 4, 8), ('Metaphase I', 'Pairs line up. The side of each homolog is random.', 4, 8),
     ('Anaphase I', 'Homologs separate. Sister chromatids stay together.', 4, 8), ('Telophase I', 'Two haploid cells. Each chromosome still has two chromatids.', 2, 4),
     ('Metaphase II', 'Chromosomes line up alone. The DNA was not copied again.', 2, 4), ('Anaphase II', 'Sister chromatids separate.', 4, 4),
     ('Four gametes', 'Each is haploid, and all four are different.', 2, 2)]
tx = ''
for k, (n, t, c, d) in enumerate(S):
    last = k == len(S) - 1
    tx += on(T(790, 46, n, 'b v', z=44) + wrap(790, 94, t, 25) + T(790, 300, 'In each cell', 'mu', z=20) + T(790, 350, str(c), 'b', z=44) + T(826, 348, 'chromosomes') + T(790, 402, str(d), 'b', z=44) + T(826, 400, 'DNA molecules') + R(k * 124.6, 446, 118, 14, 'fv'), k, 99 if last else k)
bar = ''.join(R(k * 124.6, 446, 118, 14, 'fr') for k in range(9)) + ''.join(T(a * 124.6, 490, s, 'b', z=20) for a, s in ((0, 'Interphase'), (2, 'Meiosis I'), (6, 'Meiosis II')))
save('stages', 'The stages of meiosis for two pairs of chromosomes', W, 500, cells + on(sp, 3, 3) + on(sp2, 6, 6) + M1 + P1 + P2 + M2 + bar + tx, 8)

# ---- counts for each stage
b = ''; base, u = 330, 27
D = [('G1', 4, 4), ('G2', 4, 8), ('Anaphase', 8, 8), ('Each', 4, 4), None, ('G2', 4, 8), ('Anaphase I', 4, 8), ('After I', 2, 4), ('Anaphase II', 4, 4), ('Gamete', 2, 2)]
L2 = {3: 'new cell'}
x = 0; X = []
for k, d in enumerate(D):
    if d is None: x += 40; continue
    n, c, m = d; X.append(x)
    b += R(x + 8, base - c * u, 46, c * u, 'fi up', f'style="--d:{k * .07:.2f}s"') + R(x + 58, base - m * u, 46, m * u, 'fv up', f'style="--d:{k * .07 + .05:.2f}s"')
    b += T(x + 31, base - c * u - 8, str(c), 'b', 'middle') + T(x + 81, base - m * u - 8, str(m), 'b v', 'middle')
    b += T(x + 56, base + 28, n if k != 3 else 'New cell', '', 'middle', 20)
    x += 119.7
b += line((0, base), (4 * 119.7 - 6, base)) + line((4 * 119.7 + 40, base), (W, base))
b += T(0, 30, 'Mitosis', 'b', z=28) + T(4 * 119.7 + 40, 30, 'Meiosis', 'b', z=28)
b += chrom('var(--ink)', 58).join(['<g transform="translate(40 430)">', '</g>']) + T(80, 420, 'One centromere is', z=24) + T(80, 450, 'one chromosome', 'b')
b += f'<g transform="translate(500 430)">{tid("var(--second)", 58, -1)}</g>' + T(540, 420, 'One chromatid is') + T(540, 450, 'one DNA molecule', 'b v')
save('counts', 'Chromosomes and DNA molecules in each cell, 2n = 4', W, 470, b)

# ---- comparison
rows = [('DNA is copied', 'Once', 'Once'), ('Divisions', '1', '2'), ('Homologs pair and cross over', 'No', 'Yes, in prophase I'), ('At the metaphase plate', 'Single chromosomes', 'Homologous pairs, then singles'),
        ('What separates', 'Sister chromatids', 'Homologs, then sister chromatids')]
b = T(330, 28, 'Mitosis', 'b', z=28) + T(700, 28, 'Meiosis', 'b v', z=28) + line((0, 46), (W, 46))
for k, (a, m, n) in enumerate(rows):
    y = 84 + k * 54
    b += pop(T(0, y, a, 'mu', z=20) + T(330, y, m) + T(700, y, n, 'b') + line((0, y + 18), (W, y + 18), c='th'), k * .09, 'pop')
y = 415
b += pop(T(0, y + 8, 'Daughter cells', 'mu', z=20) + ''.join(cell(370 + k * 96, y, 44) + at(370 + k * 96, y, at(-22, 0, single(MAT, 40, w=7)) + at(-8, 0, single(PAT, 40, w=7)) + at(9, 3, single(MAT, 24, w=7)) + at(23, 3, single(PAT, 24, w=7))) for k in range(2)) + T(330, 496, '2 cells, 2n, identical'), .5)
G4 = [(MAT, None, PAT), (MAT, PAT, PAT), (PAT, MAT, MAT), (PAT, None, MAT)]
b += pop(''.join(cell(744 + k * 96, y, 44) + at(744 + k * 96, y, at(-9, 0, single(a, 40, t, w=9)) + at(11, 3, single(c, 24, w=9))) for k, (a, t, c) in enumerate(G4)) + T(700, 496, '4 cells, n, all different', 'b v'), .6)
save('compare', 'Mitosis and meiosis compared', W, 506, b)

# ---- crossing over
def arm(col, h, w=30): return f'<line x1="0" y1="0" x2="0" y2="{h}" class="tid" style="stroke:var(--ground);stroke-width:{w + 6}"/><line x1="0" y1="0" x2="0" y2="{h}" class="tid" style="stroke:{col};stroke-width:{w}"/>'
up, lo, y0 = 210, 100, 40
xs0, xs1, xs3 = (130, 168, 392, 430), (205, 243, 283, 321), (70, 210, 350, 490)
A = [(MAT, 'A', 'B'), (MAT, 'A', 'B'), (PAT, 'a', 'b'), (PAT, 'a', 'b')]
b = ''
for k, (col, u1, l1) in enumerate(A):
    j = {1: 2, 2: 1}.get(k, k)
    top = arm(col, up) + T(0, 40, u1, 'w b', 'middle'); low = arm(col, lo) + T(0, lo - 12, l1, 'w b', 'middle')
    b += move(low, [(xs0[k], y0 + up + 34), (xs1[k], y0 + up + 34), (xs1[j], y0 + up + 34), (xs3[j], y0 + up + 34)])
    b += move(top, [(xs0[k], y0), (xs1[k], y0), (xs1[k], y0), (xs3[k], y0)])
for cx, k in ((149, 0), (411, 0)): b += on(C(cx, y0 + 120, 12, 'cen'), 0, 0)
for cx in (224, 302): b += on(C(cx, y0 + 120, 12, 'cen'), 1, 2)
b += on(''.join(T(x, 440, s, 'b ' + c, 'middle') for x, s, c in ((70, 'A B', ''), (210, 'A b', 'v'), (350, 'a B', 'v'), (490, 'a b', ''))) + ''.join(T(x, 472, s, c, 'middle', 20) for x, s, c in ((70, 'Parental', ''), (210, 'Recombinant', 'v'), (350, 'Recombinant', 'v'), (490, 'Parental', ''))), 3)
for k, (n, t) in enumerate((('Homologs', 'One chromosome comes from each parent. They have the same genes, but the alleles can be different.'), ('Synapsis', 'In prophase I, the homologs pair along their full length.'),
                            ('Exchange', 'Two nonsister chromatids break and join at a chiasma.'), ('Result', 'Two of the four chromatids have a new combination of alleles.'))):
    b += on(T(700, 120, n, 'b v', z=44) + wrap(700, 172, t, 31), k, 99 if k == 3 else k)
save('crossing', 'Crossing over between nonsister chromatids', W, 490, b, 3)

# ---- independent assortment
def plate(x, flip):
    l, r = (MAT, PAT); l2, r2 = (PAT, MAT) if flip else (MAT, PAT)
    return cell(x, 125, 118) + line((x, 12), (x, 238), c='th dash') + at(x - 30, 85, chrom(l, 84)) + at(x + 30, 85, chrom(r, 84)) + at(x - 30, 180, chrom(l2, 48)) + at(x + 30, 180, chrom(r2, 48))
def gam(x, y, a, c): return cell(x, y, 50) + at(x, y, at(-10, 0, single(a, 56, w=11)) + at(13, 4, single(c, 34, w=11)))
b = ''
for x, f in ((260, False), (858, True)):
    b += pop(plate(x, f) + T(x + 136, 40, 'Order 2' if f else 'Order 1', 'b'), .1 + .2 * f)
    g = ''
    for k, (a, c) in enumerate((((MAT, PAT), (PAT, MAT)) if f else ((MAT, MAT), (PAT, PAT)))):
        gx = x - 112 + 224 * k
        g += arrow(x - 50 + 100 * k, 252, gx, 300) + gam(gx - 54, 360, a, c) + gam(gx + 54, 360, a, c)
    b += frag(g)
b += frag(T(0, 480, '2 pairs give 2^2^ = 4 kinds of gamete.') + T(W, 480, '23 pairs give 2^23^ = 8,388,608.', 'b v', 'end'))
save('assortment', 'Two orders at metaphase I give four kinds of gamete', W, 496, b)
