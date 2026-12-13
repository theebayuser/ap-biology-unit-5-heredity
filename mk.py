# Writes Slides.lean: one line for each slide that holds a drawing, so that the order is easy to change.
H = '''import VersoSlides
import Deck
import Visuals
import Elements

open VersoSlides

set_option verso.code.warnLineLength 500

#doc (Slides) "Unit 5: Heredity" =>

# One set from each parent

%%%
state := some "cover"
%%%

:::box "object"
:::svg "figures/cover.svg"
:::
:::

:::box "who"
Unit 5: Heredity
:::
'''
H = H.replace(':::box "object"\n:::svg "figures/cover.svg"\n:::\n:::', '::::box "object"\n:::svg "figures/cover.svg"\n:::\n::::')
def s(tab, a, b, body): return f'\n# {a} {{class "hl"}}[{b}]\n\n%%%\nstate := some "tab:{tab}"\n%%%\n\n{body}\n'
def f(tab, a, b, n): return s(tab, a, b, f':::svg "figures/{n}.svg"\n:::')
def q(tab, a, b, ask, steps): return s(tab, a, b, f':::box "ask"\n{ask}\n:::\n\n```chain +steps\n{steps}\n```')
d = H
d += f('Meiosis', 'Meiosis halves the number,', 'fertilization restores it', 'halving')
d += f('Meiosis', 'One copy of the DNA,', 'then two divisions', 'stages')
d += f('Meiosis', 'Count centromeres,', 'then count chromatids', 'counts')
d += f('Meiosis', 'Mitosis makes copies.', 'Meiosis makes four new cells', 'compare')
d += f('Meiosis', 'Crossing over makes', 'new combinations of alleles', 'crossing')
d += f('Meiosis', 'The side of each pair is random,', 'so gametes differ', 'assortment')
d += s('Meiosis', 'Three events make', 'each child different', '''```tabcards
1 | Crossing over | Prophase I; New combinations on one chromosome
2 | Independent assortment | Metaphase I; New combinations of chromosomes
3 | Random fertilization | One egg and one sperm; New combinations of alleles
```

```equation
> 70 trillion | kinds of zygote, without crossing over
= 8,388,608 | kinds of egg
* 8,388,608 | kinds of sperm
```''')
d += q('Meiosis', 'Practice:', 'count the chromosomes', 'A cell in G1 has 2n = 8. How many chromosomes and DNA molecules does each cell have after meiosis I?', 'S phase | 8 chromosomes; 16 DNA molecules\nMeiosis I | Homologs separate, so the number halves\n> Each cell | 4 chromosomes; 8 DNA molecules')
d += f('Errors', 'Nondisjunction gives', 'n + 1 or n − 1', 'nondisjunction')
d += f('Errors', 'Read a karyotype', 'in three steps', 'karyotype')
d += f('Errors', 'Most live births with a change involve', '21, X or Y', 'births')
d += f('Crosses', 'A gene is the place.', 'An allele is the version', 'allele')
d += f('Crosses', 'One gene gives', '3 to 1', 'mono')
d += f('Crosses', 'Two independent genes give', '9 to 3 to 3 to 1', 'di')
d += s('Crosses', 'Multiply for AND,', 'add for OR', '''```equation
> 1/16 | yyrr from YyRr and YyRr
= 1/4 | yy from Yy and Yy
* 1/4 | rr from Rr and Rr
```

```equation
> 1/2 | Pp from Pp and Pp
= 1/4 | P from the mother, p from the father
+ 1/4 | p from the mother, P from the father
```''')
d += f('Crosses', 'Chi-square compares', 'data with a prediction', 'chi')
d += f('Crosses', 'The result is small,', 'so the pattern can be correct', 'chi2')
d += q('Crosses', 'Practice:', 'find the hidden genotype', 'A purple plant is crossed with a white plant (pp). The offspring are 52 purple and 48 white. What is the genotype of the purple plant?', 'White offspring | pp, so each parent gives p\nRatio | 52 to 48 is near 1 to 1\n> Purple parent | Pp, and this is a test cross')
d += f('Dominance', 'The heterozygote shows', 'the kind of dominance', 'dominance')
d += f('Dominance', 'Antibodies match', 'the antigens that are absent', 'abo')
d += f('Dominance', 'Types A and B can have', 'children of all four types', 'abocross')
d += f('Dominance', 'Genes and traits are', 'not always one to one', 'maps')
d += f('Dominance', 'One gene can hide', 'a different gene', 'epistasis')
d += f('Linkage', 'The offspring numbers', 'name the pattern', 'patterns')
d += f('Linkage', 'One child can show', 'recessive or dominant', 'pedigree')
d += f('Linkage', 'Affected sons of carrier mothers:', 'X-linked', 'xpedigree')
d += f('Linkage', 'A carrier mother gives the allele', 'to half of her sons', 'xcross')
d += f('Linkage', 'Linked genes', 'stay together in most gametes', 'linkage')
d += f('Linkage', 'Crossing over', 'measures the distance', 'map')
d += q('Linkage', 'Practice:', 'put three genes in order', 'Recombination: B and C 5%, A and B 12%, A and C 17%. What is the order?', 'Largest distance | A and C, so they are the ends\nCheck | 12 + 5 = 17\n> Order | A, B, C')
d += f('Beyond', 'Many genes make', 'a range, not a ratio', 'polygenic')
d += f('Beyond', 'Mitochondria come', 'from the mother', 'organelle')
d += f('Beyond', 'One genotype can give', 'different phenotypes', 'plasticity')
d += f('Beyond', 'One allele or one chromosome', 'can cause a disorder', 'disorders')
d += '''
# Copy once, divide twice, mix

%%%
state := some "end"
%%%

# Sources

:::box "refs"
* College Board, AP Biology Course and Exam Description, 2025: Unit 5, and the chi-square table
* OpenStax, Biology for AP Courses, section 11.1: meiosis and 2²³ gametes
* MedlinePlus Genetics: frequency, gene and inheritance of each disorder
* Campbell Biology, chapter 15: fruit fly counts and the gene map
* NDSU, PLSC 431: pea counts from Mendel and the chi-square value
* Memorial University, 4250: ABO antigens and antibodies
* UMass Amherst, Growing Hydrangeas: soil pH, aluminum and flower color
* Genome.gov, Epistasis: coat color in Labradors
:::
'''
open('Slides.lean', 'w').write(d)
