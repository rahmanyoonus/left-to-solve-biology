# Uniform sets of starting mutants on ℓ-graphs through 70 vertices

For every even $N=6,8,\ldots,70$ and every $1\le k<N$, choose a
$k$-subset of the vertices uniformly and make just those vertices
mutants. Write $\Phi_{N,k}(r)$ for their fixation probability under
Birth–death updating. Set $S_m=1+r+\cdots+r^{m-1}$. The calculation proves

$$
\Phi_{N,k}(r)<\frac{r^{N-k}S_k}{S_N}\qquad(r>1).
$$

The inequality reverses for $0<r<1$ and there is equality at $r=1$.
The right side is the well-mixed probability. Indeed, on the complete
graph the up/down rate ratio is $r$ at each interior count, so the
successive differences of the fixation probability are proportional to
$1,r^{-1},\ldots,r^{-(N-1)}$, with boundary values 0 and 1.

The official endpoint $[70,70]$ records the last size checked for $k=1$,
the initialization in the problem. The calculation gives **1,221 exact
rational functions** across 33 graph sizes, including all intermediate
counts $2\le k\le N-2$. This also proves strict suppression for any
exchangeable initial law with positive mass on intermediate configurations
($0<k<N$), by averaging against the same count distribution on the complete
graph. For independent initialization with a common probability $0<p<1$,
the well-mixed comparator is
$$
\frac{1-(1-p+p/r)^N}{1-r^{-N}}
$$
for $r\ne 1$, by the binomial theorem. The result concerns uniform placement
conditional on the count. It gives no such guarantee for a particular
fixed set or an arbitrary spatial bias. The finite endpoint leaves larger
orders untested.

## Reproduction and coefficient access

Run `python -I run.py` in the project environment. The normal run checks
every case. To extract the full exact polynomials in ascending powers of
$r$, run `python -I run.py --polynomials 70 2` for two initial mutants
at order 70, or `python -I run.py --polynomials 12` for a singleton at
order 12. This separate output mode takes an even $N$ in the stated range
and an optional $k$ (default 1). It checks the requested order before
printing. Large orders have many megabytes of digits.

## The chain

Write $N=2n+2$. Use $(i,j,a,b)$ for mutant counts in the two halves of
the clique and the two tip indicators. Within-half permutations and
simultaneous exchange of halves and tips are graph automorphisms.
`chain` takes the lexicographically first representative under exchange,
orders by total count and removes the two absorbing states. There are
$(n+1)(2n+3)-2$ remaining orbits.

Drop the common normalization by total fitness and multiply all rates by
$2n(n+1)$. The weight per parent is then $n+1$ in the clique and $2n$
at a tip, with an additional $r$ for mutant parents. Each target group
contributes its number of opposite-type targets times the sum of weights
of eligible parents. For example, with $m=i+j$, the two upward rates
for the first half and its tip, before multiplication by $r$, are
$(n-i)((n+1)m+2na)$ and $(1-a)((n+1)i+2nb)$. An opposite-type parent
cannot be the target. Swapping the groups and complementing the bits
and counts give the other rates. Same-type replacements cancel.

Divide the rates in each row by their common gcd. Let $L$ be total
downward rates on the diagonal minus the transient downward rates,
and let $U$ be the analogous upward matrix without $r$. Denote by $b_*$
the vector of upward rates to fixation, also without $r$. First-step
conditioning gives
$$
(L+rU)f=rb_*.
$$
The connected graph permits a path to absorption from every transient
state for $r>0$. Since the chain is finite the solution is unique.
For the permutation $C$ that complements the mutant set the program
checks $C^2=I$, $CLC=U$, $U\mathbf 1=b_*$ and $L\mathbf 1=Cb_*$,
as well as triangular order and positive diagonal entries.

## Exact integer certificate

The search hands `certify` a list of Python integers. The checker
requires that it define a palindromic polynomial $Q$ of odd degree
$D=2h+1$ with all coefficients positive. Starting with $F_0=0$, solve
$$
L F_t=b_* Q_{t-1}-U F_{t-1}\qquad (1\le t\le h).
$$
The symbols $F_t$ denote coefficient vectors. In forward substitution,
indices below the current row already hold $F_t$ and those at or above
it still hold $F_{t-1}$. For a division $x=dy+e$ with $0<e<d$, multiply
the entire construction by $c=d/\gcd(d,e)$ and use $cy+ce/d$ at that
entry. All earlier homogeneous identities scale together. The program
also scales all stored sums and $Q$.

Define $F_{D-t}=Q_t\mathbf 1-CF_t$ for $0\le t\le h$. With coefficients
outside the range taken as zero, the residual
$R_t=LF_t+UF_{t-1}-b_*Q_{t-1}$ satisfies $R_{D+1-t}=-CR_t$ by the
checked matrix identities. The program explicitly tests the only
remaining equation, $R_{h+1}=0$, in every transient row. This proves
$(L+rU)F=rb_* Q$ identically. Thus $f=F/Q$ for every $r>0$.

The orbit of $(i,j,a,b)$ has weight $\binom ni\binom nj$ times 2
unless $(i,a)=(j,b)$, in which case the multiplier is 1. For each
level $k$ the weights must sum to $\binom Nk$. Let $P_k$ be the
weighted sum of the $F$ polynomials on that level and $W_k=\binom Nk Q$.
Complementation bijects labeled subsets of sizes $k$ and $N-k$, preserving
orbit weights, so the opposite coefficient is
$[r^{D-t}]P_{N-k}=\binom Nk Q_t-[r^t]P_k$. This allows all levels to be
computed in one solve. The answer is $\Phi_{N,k}=P_k/W_k$. In particular
the singleton average is $(nf_{\rm core}+f_{\rm tip})/(n+1)$.

## Polynomial signs and independent checks

For every $k$ form
$$
G_k=r^{N-k}S_k W_k-S_N P_k.
$$
The two sliding sums in `running` compute the coefficients of $-G_k$.
Their cumulative sums `part` are all nonnegative, include a strictly
positive term and end at zero. Equivalently $G_k=(r-1)H_k$ with
nonnegative coefficients of $H_k$ and at least one positive coefficient.
This is a coefficient certificate after $r=1+t$ since every $(1+t)^j$
has nonnegative coefficients. In Bernstein form, putting $x=t/(1+t)$
and $m=\deg H_k$ gives
$(1-x)^m H_k(1/(1-x))=\sum_j H_{k,j}(1-x)^{m-j}$, a positive sum
on $0<x<1$ after omitting zero terms. Multiplication of each term by
$(x+(1-x))^j$ gives a common Bernstein degree $m$. Since $S_N W_k>0$
for $r>0$, this proves all three comparisons.

For each even order through 14, `validate` separately constructs vertex
adjacency bit masks and every labeled transient row, counting parents
from the graph. At three seeded random rational fitnesses per order it
uses a trial solution constant on count classes with the halves kept
distinct. Integer elimination and rational back substitution on
representative rows give candidate values. They are lifted to all
$2^N$ configurations, with boundary values 0 and 1. The code checks
each original labeled equation exactly, so uniqueness verifies the
full solution independently of the proposed polynomial and of any
assumption about the trial subspace. It compares all its count averages
to the rational functions by exact cross multiplication.

## How the search stays within the replay budget

The modular search is expendable. Only the subsequent integer certificate
and independent rational comparisons determine acceptance. No error
estimate for floating point operations or assumption about a generic
minimal polynomial is needed.

For $T=-L^{-1}U$ one has $CTC=T^{-1}$. A symmetric starting vector
and three sparse symmetric observations therefore give three sequences
with equal moments at exponents $j$ and $-j$. Grouping layers by parity
makes the two neighboring layers contiguous for each matrix product.
`fold` sums neighboring moments, reflecting at zero, to get moments of
$T+T^{-1}$. For guessed degree $d=(n+1)^2$ the three sequences use
$d+\lceil d/3\rceil$ samples apiece from a **single** iteration, in
place of $2d$ iterations for one observation. `joint_recurrence`
fits one recurrence, retaining a separate pivot from each observation
and discarding moduli with a zero pivot.

For reconstruction, `valuations` lists guesses for the common factors
of determinant coefficients. They came from modular elimination at
sample arguments in extensions of small prime power rings. Divide
$\det L$ by the indicated product to scale the modular recurrence,
then use centered Chinese remaindering to obtain coefficients of $H$.
The search takes the primitive part of
$r^d H(r+1/r)/(1+r)$ as its proposal. Bad scale guesses, unlucky
projections, insufficient precision or errors in the numerical search
can cause rejection. They cannot bypass the coefficient equations or
the sign tests. The program refuses to run with assertions disabled.

## Prior work and attribution

The model comes from [Alcalde Cuesta, González Sequeiros and Lozano
Rojo (2017)](https://doi.org/10.1371/journal.pone.0180549).
The proposed general singleton proofs in [PR 97](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/97)
and [PR 162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162)
are separate from this finite computation.

The checker adapts the reciprocal polynomial certificate and moment
method of woud420, [PR 344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344)
(through 66), building on [PR 289](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/289)
and [PR 322](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/322).
Faisven22's [PR 362](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/362)
reports singleton coverage through 68 and inspired the use of centered
moduli and contiguous blocks. See also brightburrow's
[PR 7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/7)
and matthew-walters' [PR 395](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/395)
on biased singleton placement. The present calculation uses three
observations, parity layout, a reduced reconstruction scale and
orbit-weighted certificates for all counts. Developed with OpenAI
Codex. Adapted material is shared under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
