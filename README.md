# Noncommutative Arf spheres and their matrix points

Use Python 3.8 or later. All five scripts use the standard library only.
Run them in this directory with assertions enabled.

```sh
python3 -B arf.py
python3 -B sizes.py
python3 -B models.py
python3 -B charts.py
python3 -B schemes.py
```

The first script checks explicit matrices over the ground fields
$F=\mathbb Q,\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_7$.
All entries are integral before reduction. In a word, $i$ denotes $x_i$
and $-i$ denotes $y_i$ for $i>0$.

## Cycles, marks and excursions

Both constructions satisfy the two sphere equations. The last basis
vector $e_*$ has index $k-1$ in a matrix of size $k$. The script takes
$m,d=1,\ldots,12$.

- **Distance zero.** For $k=m+1$ the shift cycles $m$ vectors and fixes
  $e_*$. The marks $E_{0,0}$ and $E_{0,*}$ fail to commute at relative
  shift zero modulo $m$. The words $x_2y_1x_3$ and $x_3y_1x_2$ yield
  $E_{0,*}$ and zero.
- **Positive distances.** For $k=d+1$ the shift cycles $d$ vectors
  and sends $e_*$ to $e_*+e_0$. For every $-2d\le h\le 2d$, writing
  $h=qd+j$ with $0\le j<d$, the script checks that the translate of
  $A=E_{0,0}$ is $E_{j,j}-qE_{j,*}$.
- **Tails.** The same positive example separates
  $D=\{d,d+1,\ldots\}$ from $E=\{d+1,d+2,\ldots\}$. The first
  failing loop swap is at distance $d$, giving $A-E_{0,*}$ and $A$.
- **Excursions.** For each $d$, the script tries every comparison set
  $E\subseteq\{1,\ldots,d-1\}$. When $0,d$ are disconnected in the
  distance graph, it builds the two walks, checks the matching and every
  inversion, and verifies the length bound $2\lfloor(d+2)^2/4\rfloor$.
  The two products differ by a signed matrix unit.

Across the twelve distances there are 4,095 comparison sets, of which
120 give disconnected endpoints. Each field should give the counts
`12  12  12  120`. The paper proves the general statements.

## Further size checks

Run `python3 sizes.py` in the same folder for both rows of the final table.
For $m=1,\ldots,12$ this tests the triangular examples using the binomial
polynomial $\binom{d+m-1}{2m-1}$ over all five fields in the first row
and $\prod_{j=1}^{m-1}(d^2-j^2)$ over the rationals in the second.
It also checks the unitary examples by exact products of projections
up to scalar multiples and by the two local unitary marks. The tests
verify the examples. The lower bounds are proved in the paper.

## The real quotient, compact periods and triangular points

The checks in `models.py` cover four calculations.

- **Free sphere.** Count words avoiding $ac$ and $ab$ by last letter,
  giving $z$ weight 2 and every other letter weight 1. Multiply the
  resulting series by $1-(2N-1)t+t^2$ through weight 24 for $2\le N\le8$.
  Separately, reduce words in the two shifted sphere relations to construct
  the matrices of left multiplication modulo an augmentation power.
  The two sphere equations and triangularity are checked over the integers
  in dimensions 609 ($N=2$, modulo $I^7$) and 696 ($N=3$, modulo $I^5$).
- **Binomial translation.** For sizes 1 through 16 and starting heights
  $-24,\ldots,24$, the script checks the unipotent shift on the binomial
  rows and computes the consecutive determinants by integer elimination.
  Each pivot is 1, so the determinants remain 1 over every field.
- **Half-commutation.** For $N=2$ enumerate the scalar pairs $a,b$ with
  $a^t b=1$ over each of the four finite fields. The 6, 24, 120 and 336
  resulting two by two models satisfy the sphere and half-commutation
  equations. The two generators commute exactly when $ab^t$ is symmetric.
- **Periods.** In dimension $d$ take the $d$ successive cyclic matrix
  units, padding with zero coordinates if $N>d$. The script tests
  $z_i W z_j=z_j W z_i$ for periods $p=1,\ldots,24$ and $d=1,\ldots,12$,
  where $W$ has length $p-1$. It suffices to check cyclic paths, since
  every nonzero side is a path and swapping twice restores the word.
  For these models the relation holds exactly when $d$ divides $p$.

## Square-zero marks and the two commutator charts

Run `charts.py` for two independent tests.

For $2\le m\le12$ take $R=F[u,v]/(u^2,v^2)$ and let $T$ be conjugation
by the cyclic shift on $m$ letters. For the two marks $A=uE_{10}$ and
$B=vE_{01}$, only the coefficient of $uv$ in the mixed products can
survive. The script computes both orders over the integers for each
residue of the shift. Both $A T^d(B)$ and $T^d(B)A$ vanish if $m$ does
not divide $d$. At $d=0$ the difference is $uv(E_{11}-E_{00})$.

For the Hilbert series take $q=2N-2$ chart variables and $s=t-1$.
The program truncates the free algebra after weight $r$ and constructs
the relations $[a,(1+s)^d b(1+s)^{-d}]$ for every pair of chart variables
and every possible left and right multiplier word in this truncation.
For $D=\mathbb N$ it uses $d=0$. For $D=\emptyset$ the consecutive
values $0,\ldots,r-2-l$ suffice when the multipliers have combined
length $l$. The coefficients are integer-valued polynomials in $d$
of degree at most $r-2-l$, so finite differences give every integer
shift even after reduction modulo a prime.

Elimination with shortest words first gives the dimensions of the
successive quotients by augmentation powers. The script compares these
dimensions with the predicted coefficients of $1/((1-t)^q-t)$ and
$(1-t)^{-1}\prod_{j\ge1}(1-t^j)^{-q}$ over all five fields.

| $N$ | $r$ | Shift zero | All shifts |
|---|---|---|---|
| 2 | 6 | 1, 3, 8, 21, 55, 144, 377 | 1, 3, 8, 18, 38, 74, 139 |
| 3 | 5 | 1, 5, 19, 69, 250, 907 | 1, 5, 19, 59, 164, 416 |

## First distinguishing size for schemes

For each $2\le m\le12$, the script `schemes.py` takes one splitting prime
and every prime divisor $p$ of $m$. It writes $m=rq$, where $q$ is the
$p$-part of $m$, and works in $K[\eta]/(\eta^q)$ over a suitable finite
field $K$. It checks the pairing of the labels and counts the retained
diagonal entries, which must number $\lfloor(m+3)/2\rfloor$. For each
$-m\le d\le m$ it checks both orders of the matrix units and the weighted
sum giving the mixed commutator. Its coefficient is $r\eta^{q-1}$ at
multiples of $m$ and zero elsewhere. These tests check the witnesses for
the upper bound. The recurrence in the paper supplies the lower bound.

These finite checks illustrate the constructions. General faithfulness
and separation are proved in the paper.
