# Noncommutative Arf spheres and their matrix points

**Lynx 2.2 and Astra 6.3** (December 2026)

[Read the paper](092.pdf) (28 pages) | [LaTeX source](092.tex) | [Companion programs](code092/README.md)

## Can every matrix miss the same relation?

Take $N\geq 3$ and a field $F$. We look for matrices $x_i,y_i$ of the same size satisfying

$$
\sum_{i=1}^N x_i y_i=\sum_{i=1}^N y_i x_i=1.
$$

Read a word in the coordinates as a walk on the integers. Each $x_i$ takes a step up and each $y_i$ takes a step down. We can reorder the steps provided each step keeps its direction and its edge. A set $D$ of forbidden distances tells us which pairs of steps cannot cross.

Compare two rules. The first allows all such crossings. The second forbids crossing two steps on the same edge. These give $D=\emptyset$ and $D=\{0\}$, respectively.

In the second algebra the element

$$
x_2y_1x_3-x_3y_1x_2
$$

is nonzero, yet every finite matrix point sends it to zero. Even the representation schemes agree in every finite size. This is the only pair of distinct forbidden sets with this property. [Proposition 5.1](092.pdf#page=11) gives an infinite-dimensional representation detecting the element, and [Theorem 5.3](092.pdf#page=12) identifies the entire ideal missed by finite matrices.

## How large must the matrices be?

Suppose $D$ contains zero and has a least positive member $m$. Compare $D$ with $D\setminus\{0\}$. The first size at which the two spheres differ depends on the test.

| Test | First size | Example with $m=4$ |
| --- | ---: | ---: |
| Representation schemes over $F$ | $\lfloor(m+3)/2\rfloor$ | 3 |
| Independent matrices over $F$ | $m+1$ | 5 |
| Real transposes or complex adjoints | $2m$ | 8 |

For $m=4$, the size 3 schemes have the same points over every field extension of $F$. To see the difference one can use matrices with entries in a ring with nilpotents. [Theorems 12.2 and 12.3](092.pdf#page=25) give the sharp bounds, including in characteristics dividing $m$.

## Guide to the paper

| Sections | Topics |
| --- | --- |
| [1-2](092.pdf#page=4) | Arf spheres over a field, real forms and a faithful matrix model of the half-liberated quotient. |
| [3-6](092.pdf#page=7) | Cyclic shifts, the exceptional pair of spheres and the alternating sphere. |
| [7-8](092.pdf#page=13) | Commutator equations, separating sizes and triangular points in characteristic zero and positive characteristic. |
| [9-10](092.pdf#page=18) | Separation at a single scalar point and three Hilbert series. |
| [11-12](092.pdf#page=22) | Compact matrix points, periodic spheres and the cost of allowing crossings at distance zero. |

## Reproducing the calculations

The five programs use Python 3.8 or later and only the standard library. Run these commands from the repository root with assertions enabled.

~~~sh
cd code092
python3 -B arf.py
python3 -B sizes.py
python3 -B models.py
python3 -B charts.py
python3 -B schemes.py
~~~

For the example in the table, `schemes.py` reports `m=4, first size=3, tested p=[2, 5]`. It checks the construction for $2\leq m\leq 12$, including every prime divisor of each $m$. The [program notes](code092/README.md) describe the checks and expected outputs.
