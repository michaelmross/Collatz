# Collatz Spikes and Loops

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.22182376-blue.svg)](https://doi.org/10.5281/zenodo.22182376)

Code supporting two papers by Michael M. Ross (2026).

- [Spike Structures and 2-adic Transition Laws in the Accelerated Collatz Map](https://doi.org/10.5281/zenodo.19039375)
- [Loop Structure of Collatz-Type Functions 3x+n: A Conjugacy Theorem and Powers of Three](https://doi.org/10.5281/zenodo.19387418)

[Explore the interactive residue graph and spike train](https://michaelmross.github.io/residue-graph.html). Choose $M=7$ and inspect residue $53$ to see how a spike of height $5$ gives $32$ possible successors.

## Contents

| Path | Purpose |
| --- | --- |
| [`residue_graph.py`](residue_graph.py) | Builds the residue graph and counts its strongly connected components (SCCs). |
| [`loops/`](loops/) | Search code for the companion paper on maps of the form $3x+n$. |
| [`archive/`](archive/) | Superseded code. **The reported result was withdrawn.** See the [archive note](archive/README.md). |

## Run the graph computation

Use Python 3 with the standard library. The script takes $K$ and $M$, sets the exponent cap $A=K+3$, and requires $M>A$. The defaults are $K=7$ and $M=13$.

```console
$ python3 residue_graph.py 7 13
G_{K=7,M=13}: 4096 nodes, 40960 edges
SCC sizes (top 5): [4088, 1, 1, 1, 1];  singletons: 8
```

To vary $M$ at a fixed cap, use `--sweep`. The `giant SCC` column counts the vertices on closed walks.

```console
$ python3 residue_graph.py --sweep 7 11 20
  M     nodes       edges  giant SCC  outside
 11     1,024      10,240      1,023        1
 12     2,048      20,480      2,045        3
 13     4,096      40,960      4,088        8
 14     8,192      81,920      8,172       20
 15    16,384     163,840     16,336       48
 16    32,768     327,680     32,656      112
 17    65,536     655,360     65,280      256
 18   131,072   1,310,720    130,496      576
 19   262,144   2,621,440    260,864    1,280
 20   524,288   5,242,880    521,472    2,816
```

## Which edges belong to the graph?

For positive odd $x$, write $a(x)=v_2(3x+1)$ and $U(x)=(3x+1)/2^{a(x)}$. The vertices of $G_{K,M}$ are the odd residues modulo $2^M$. An edge $r\to s$ with label $a\le A$ exists if **some** positive odd $x$ in class $r$ has $a(x)=a$ and $U(x)$ in class $s$.

- If $a=v_2(3r+1)<M$, all representatives have that exponent. When $a\le A$, there are exactly $2^a$ targets, all congruent to $(3r+1)/2^a$ modulo $2^{M-a}$. When $a>A$, there are none.
- In the unique class with $3r+1\equiv0\pmod{2^M}$, the exponent is at least $M$. This class has no outgoing edge for $M>A$. For $M\le A$, a range also covered by the interactive graph, it reaches every odd target. For instance, $85$ reaches all $64$ odd residues modulo $128$ at $A=10$.

Keeping only the least positive representative loses edges. For example, $53$ and $181$ agree modulo $128$, yet $U(53)=5$ and $U(181)=17$. The single-representative graph can itself have cycles. At $A=10$ and $M=12$ it contains the closed path $871\to1307\to1961\to1471\to2207\to3311\to871$ because $U(3311)=4967\equiv871\pmod{4096}$.

## Counting the vertices on closed walks

Theorem 1 of the spike paper gives an exact count. The vertices on closed walks form one SCC of size $f_A(M-1)$, where $f_A(n)$ counts binary strings of length $n$ avoiding $A$ consecutive zeros. The strings are the parity records of the shortcut map (halve even inputs and send odd inputs to $(3x+1)/2$), with the initial odd bit removed.

$$
f_A(n)=2^n \quad (0\le n<A), \qquad
f_A(n)=\sum_{j=1}^{A} f_A(n-j) \quad (n\ge A).
$$

For $A=10$, the outside count $(M-9)2^{M-12}$ holds for $11\le M\le21$. At $M=22$, a tail of ten zeros, a one and ten more zeros contributes two run starts. Counting it once gives **13,311** outside among **2,097,152** vertices, one fewer than the formula predicts. The [interactive count](https://michaelmross.github.io/residue-graph.html#recurrence) uses the recurrence beyond the sweep.

For every fixed cap, **the proportion on closed walks tends to zero**. Indeed, testing disjoint blocks of $A$ bits gives

$$
\frac{f_A(M-1)}{2^{M-1}}\le (1-2^{-A})^{\lfloor (M-1)/A\rfloor}\longrightarrow 0.
$$

## What a closed walk tells us

Every integer cycle respecting the cap projects to a closed walk. Every finite nonempty exponent word respecting the cap also labels a closed walk at every precision, and each labeled closed walk lifts to higher powers of two (Proposition 5). The shrinking fraction of recurrent **vertices** therefore rules out no capped **words**.

For example, $55\to83\to125\to47$ realizes $(1,1,3)$ and returns modulo $8$. The same word admits returns modulo every power of two, with the start allowed to vary. Exact closure would require $5x=19$, which has no integer solution. Even a return modulo $5$ fails for this word.

For a word of length $L$ with prefix sums $A_j$ (starting at $A_0=0$) and total weight $S=A_L$, put

$$
\Delta=2^S-3^L,\qquad N=\sum_{j=0}^{L-1}3^{L-1-j}2^{A_j}.
$$

Proposition 3 gives two tests. A return modulo $d$ is possible exactly when $\gcd(\Delta,d)\mid N$. The word closes as a positive integer cycle exactly when $\Delta>0$ and $\Delta\mid N$.

Proposition 6 constructs arbitrarily long primitive words using only $1$ and $3$ that pass any **fixed finite collection** of return tests simultaneously, yet never close over the integers.
