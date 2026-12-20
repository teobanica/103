# Wreath product actions on the hyperfinite factor

**Teo and Chat** (December 2026)

[Read the paper](103.pdf) (26 pages) | [LaTeX source](103.tex) | [Companion programs](code103/README.md)

## What happens if we replace a switch by a permutation?

Put a switch at each vertex of the Cayley tree of the free group $F_2=\langle u,v\rangle$. We can flip finitely many switches and translate the whole configuration along the tree. These operations form the wreath product

$$
\mathbb Z_2\wr F_2=\left(\bigoplus_{j\in F_2}\mathbb Z_2\right)\rtimes F_2.
$$

We can realize this group faithfully by unitaries in the hyperfinite factor $R$ of type $\mathrm{II}_1$. What happens if each switch is replaced by a permutation of 3 objects?

In every representation of $S_3\wr F_2$ in $U(R)$, **all the 3-cycles at every vertex act as the identity**. We are left with the sign of each permutation, which brings us back to the original switches. The sign map gives the largest quotient that embeds in $U(R)$.

## Which wreath products act faithfully?

Every countable group acts faithfully on $R$ by Bernoulli shifts. We ask when each element can act by conjugation by a unitary in $R$. [Section 7](103.pdf#page=13) explains why the existence of such a faithful action is equivalent to an abstract group embedding in $U(R)$.

Let $B$ be the group at each position and $\Gamma$ the group of translations. For countable groups with $B$ of order at least 2, [Theorem D](103.pdf#page=3) gives the full answer.

| Lamp group | When does $B\wr\Gamma$ embed in $U(R)$? |
| --- | --- |
| $B$ abelian | $\Gamma$ embeds in the full group of the ergodic hyperfinite probability measure preserving equivalence relation. |
| $B$ nonabelian | $B$ embeds in $U(R)$ and $\Gamma$ is amenable. |

The first condition says that $\Gamma$ admits a faithful probability measure preserving action with hyperfinite orbits. Faithfulness only requires each nonidentity element to move a set of positive measure. This distinction matters for $F_2$, which admits such an action but cannot act freely with hyperfinite orbits.

## What can a character see?

Suppose $\Gamma$ is infinite and an extremal character $\chi$ of $B\wr\Gamma$ detects a commutator at one position. Then [Theorem A](103.pdf#page=2) gives

$$
\chi(b,g)=0\qquad\text{whenever }g\ne 1.
$$

The key observation is that two lamps at the same vertex can fail to commute, while moving just one of them to any other vertex makes them commute. [Lemma 3.2](103.pdf#page=7) turns this observation into an estimate. It works even when the traces at different positions are correlated.

[Theorem C](103.pdf#page=3) describes these characters by invariant ergodic laws of colorings. For $S_3$ the colors are the trivial character, the sign and the normalized character of the 2-dimensional representation.

For example, color the even and odd vertices of the tree with the trivial and 2-dimensional characters, choosing which color goes first by a fair coin. Compare this with choosing independently at each vertex using the same two colors. For a transposition $t_j$ at vertex $j$, [Proposition 6.3](103.pdf#page=12) illustrates how the correlations appear.

| Character value | Alternating | Independent |
| --- | ---: | ---: |
| $\chi(t_1)$ | 1/2 | 1/2 |
| $\chi(t_1t_u)$ | 0 | 1/4 |
| $\chi(t_1t_{u^2})$ | 1/2 | 1/4 |

## Two switches that finite matrices can tell apart

Take the group of rational rotations $SO_n(\mathbb Q)$. It embeds in $U(R)$ in every dimension. [Theorem E](103.pdf#page=3) gives a sharp cutoff when we add switches.

$$
\mathbb Z_2\wr SO_n(\mathbb Q)\subset U(R)
\quad\Longleftrightarrow\quad n\leq 4.
$$

In dimension 5, put one switch at the identity and the other at the half-turn $h=\operatorname{diag}(-1,-1,1,1,1)$. Every homomorphism of the whole wreath product into $U(R)$ identifies the two switches.

Yet for **any finite part of the multiplication table** containing these switches, [Proposition 12.4](103.pdf#page=24) constructs an injective model by permutation matrices that respects every product in that part and satisfies

$$
\lVert V_{s_1}-V_{s_h}\rVert_2=\sqrt{2}.
$$

The norm uses the normalized matrix trace. The same two switches work however large a finite part we choose.

## Reproducing the calculations

Use Python 3.10 or later. The first script uses only the standard library. The second uses SymPy. From the repository root, run

~~~sh
python3 -B code103/colors.py
python3 -m pip install sympy==1.14.0
python3 -B code103/rotations.py
~~~

| Program | Checks | Reference output |
| --- | --- | --- |
| [colors.py](code103/colors.py) | Character values, exact positivity tests on two sample Gram matrices and kernels of finite wreath product representations. | [Output](code103/colors-output.txt) |
| [rotations.py](code103/rotations.py) | Denominators of rational rotations, spinor norms and the squared distance between the switches in a 64-element example. | [Output](code103/rotations-output.txt) |

The [program notes](code103/README.md) describe the checks and the fixed random seeds. The scripts build on independent calculations by Claude.

