import VersoSlides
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

::::box "object"
:::svg "figures/cover.svg"
:::
::::

:::box "who"
Unit 5: Heredity
:::

# Meiosis halves the number, {class "hl"}[fertilization restores it]

%%%
state := some "tab:Meiosis"
%%%

:::svg "figures/halving.svg"
:::

# One copy of the DNA, {class "hl"}[then two divisions]

%%%
state := some "tab:Meiosis"
%%%

:::svg "figures/stages.svg"
:::

# Count centromeres, {class "hl"}[then count chromatids]

%%%
state := some "tab:Meiosis"
%%%

:::svg "figures/counts.svg"
:::

# Mitosis makes copies. {class "hl"}[Meiosis makes four new cells]

%%%
state := some "tab:Meiosis"
%%%

:::svg "figures/compare.svg"
:::

# Crossing over makes {class "hl"}[new combinations of alleles]

%%%
state := some "tab:Meiosis"
%%%

:::svg "figures/crossing.svg"
:::

# The side of each pair is random, {class "hl"}[so gametes differ]

%%%
state := some "tab:Meiosis"
%%%

:::svg "figures/assortment.svg"
:::

# Three events make {class "hl"}[each child different]

%%%
state := some "tab:Meiosis"
%%%

```tabcards
1 | Crossing over | Prophase I; New combinations on one chromosome
2 | Independent assortment | Metaphase I; New combinations of chromosomes
3 | Random fertilization | One egg and one sperm; New combinations of alleles
```

```equation
> 70 trillion | kinds of zygote, without crossing over
= 8,388,608 | kinds of egg
* 8,388,608 | kinds of sperm
```

# Practice: {class "hl"}[count the chromosomes]

%%%
state := some "tab:Meiosis"
%%%

:::box "ask"
A cell in G1 has 2n = 8. How many chromosomes and DNA molecules does each cell have after meiosis I?
:::

```chain +steps
S phase | 8 chromosomes; 16 DNA molecules
Meiosis I | Homologs separate, so the number halves
> Each cell | 4 chromosomes; 8 DNA molecules
```

# Nondisjunction gives {class "hl"}[n + 1 or n − 1]

%%%
state := some "tab:Errors"
%%%

:::svg "figures/nondisjunction.svg"
:::

# Read a karyotype {class "hl"}[in three steps]

%%%
state := some "tab:Errors"
%%%

:::svg "figures/karyotype.svg"
:::

# Most live births with a change involve {class "hl"}[21, X or Y]

%%%
state := some "tab:Errors"
%%%

:::svg "figures/births.svg"
:::

# A gene is the place. {class "hl"}[An allele is the version]

%%%
state := some "tab:Crosses"
%%%

:::svg "figures/allele.svg"
:::

# One gene gives {class "hl"}[3 to 1]

%%%
state := some "tab:Crosses"
%%%

:::svg "figures/mono.svg"
:::

# Two independent genes give {class "hl"}[9 to 3 to 3 to 1]

%%%
state := some "tab:Crosses"
%%%

:::svg "figures/di.svg"
:::

# Multiply for AND, {class "hl"}[add for OR]

%%%
state := some "tab:Crosses"
%%%

```equation
> 1/16 | yyrr from YyRr and YyRr
= 1/4 | yy from Yy and Yy
* 1/4 | rr from Rr and Rr
```

```equation
> 1/2 | Pp from Pp and Pp
= 1/4 | P from the mother, p from the father
+ 1/4 | p from the mother, P from the father
```

# Chi-square compares {class "hl"}[data with a prediction]

%%%
state := some "tab:Crosses"
%%%

:::svg "figures/chi.svg"
:::

# The result is small, {class "hl"}[so the pattern can be correct]

%%%
state := some "tab:Crosses"
%%%

:::svg "figures/chi2.svg"
:::

# Practice: {class "hl"}[find the hidden genotype]

%%%
state := some "tab:Crosses"
%%%

:::box "ask"
A purple plant is crossed with a white plant (pp). The offspring are 52 purple and 48 white. What is the genotype of the purple plant?
:::

```chain +steps
White offspring | pp, so each parent gives p
Ratio | 52 to 48 is near 1 to 1
> Purple parent | Pp, and this is a test cross
```

# The heterozygote shows {class "hl"}[the kind of dominance]

%%%
state := some "tab:Dominance"
%%%

:::svg "figures/dominance.svg"
:::

# Antibodies match {class "hl"}[the antigens that are absent]

%%%
state := some "tab:Dominance"
%%%

:::svg "figures/abo.svg"
:::

# Types A and B can have {class "hl"}[children of all four types]

%%%
state := some "tab:Dominance"
%%%

:::svg "figures/abocross.svg"
:::

# Genes and traits are {class "hl"}[not always one to one]

%%%
state := some "tab:Dominance"
%%%

:::svg "figures/maps.svg"
:::

# One gene can hide {class "hl"}[a different gene]

%%%
state := some "tab:Dominance"
%%%

:::svg "figures/epistasis.svg"
:::

# The offspring numbers {class "hl"}[name the pattern]

%%%
state := some "tab:Linkage"
%%%

:::svg "figures/patterns.svg"
:::

# One child can show {class "hl"}[recessive or dominant]

%%%
state := some "tab:Linkage"
%%%

:::svg "figures/pedigree.svg"
:::

# Affected sons of carrier mothers: {class "hl"}[X-linked]

%%%
state := some "tab:Linkage"
%%%

:::svg "figures/xpedigree.svg"
:::

# A carrier mother gives the allele {class "hl"}[to half of her sons]

%%%
state := some "tab:Linkage"
%%%

:::svg "figures/xcross.svg"
:::

# Linked genes {class "hl"}[stay together in most gametes]

%%%
state := some "tab:Linkage"
%%%

:::svg "figures/linkage.svg"
:::

# Crossing over {class "hl"}[measures the distance]

%%%
state := some "tab:Linkage"
%%%

:::svg "figures/map.svg"
:::

# Practice: {class "hl"}[put three genes in order]

%%%
state := some "tab:Linkage"
%%%

:::box "ask"
Recombination: B and C 5%, A and B 12%, A and C 17%. What is the order?
:::

```chain +steps
Largest distance | A and C, so they are the ends
Check | 12 + 5 = 17
> Order | A, B, C
```

# Many genes make {class "hl"}[a range, not a ratio]

%%%
state := some "tab:Beyond"
%%%

:::svg "figures/polygenic.svg"
:::

# Mitochondria come {class "hl"}[from the mother]

%%%
state := some "tab:Beyond"
%%%

:::svg "figures/organelle.svg"
:::

# One genotype can give {class "hl"}[different phenotypes]

%%%
state := some "tab:Beyond"
%%%

:::svg "figures/plasticity.svg"
:::

# One allele or one chromosome {class "hl"}[can cause a disorder]

%%%
state := some "tab:Beyond"
%%%

:::svg "figures/disorders.svg"
:::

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
