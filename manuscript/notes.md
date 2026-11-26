
# msim: A Simulator for Discrete and Continuous Morphological Evolution

**Xueer Liu**<sup>1</sup> and **Chi Zhang**<sup>2,3</sup>

<sup>1</sup> School of Life Sciences, Yunnan University, Kumming 650500, Yunnan, China  
<sup>2</sup> Key Laboratory of Vertebrate Evolution and Human Origins, Institute of Vertebrate Paleontology and Paleoanthropology, Chinese Academy of Sciences, Beijing 100044, China  
<sup>3</sup> University of Chinese Academy of Sciences, Beijing 101408, China

**Abstrat**  

Morphological characters are important data sources in phylogenetics and are often the only phylogenetic information available for fossils. Simulation is a crucial tool in the development of phylogenetic methods because it provides data with known evolutionary history, allowing researchers to assess the robustness and statistical properties of new analytical approaches. However, many morphological simulators typically focus on a single data type or require users to implement additional features themselves. Here, we introduce `msim`, a user-friendly program for simulating both discrete and continuous characters along phylogenetic trees under continuous-time Markov chains and Brownian motion. `msim` can simulate not only independent but also correlated data by using a combined state matrix for discrete characters and a variance–covariance matrix for continuous characters. It also accommodates evolutionary rate heterogeneity and partitioned simulations. Currently, models such as logical dependencies, the Ornstein–Uhlenbeck process, and Dollo evolution are not implemented. Single output format and the lack of a graphical user interface also remain to be addressed in future versions.

**Keywords:** Brownian motion, correlated characters, Markov chain, rate heterogeneity, simulation

**Corresponding author:** Chi Zhang  
**Email:** zhangchi@ivpp.ac.cn



## Introduction

Simulation is a central tool in the development of phylogenetic methods. Data generated on known
trees under known parameters allow developers to validate the implementation of new models and
algorithms, to compare the accuracy and precision of competing methods, and to assess how robust
these methods are when their assumptions are violated. For molecular sequences, mature simulators
such as Seq-Gen (Rambaut and Grassly 1997) and INDELible (Fletcher and Yang 2009) have long
supported such studies, and the models of sequence evolution that they implement are well
established.

Morphological characters play an increasingly important role in phylogenetics. They are the only
source of phylogenetic information for most fossil taxa, and they make it possible to place fossils
in phylogenies and to date trees using total-evidence approaches (Ronquist et al. 2012b; Zhang et
al. 2016). Discrete morphological characters are usually analysed under the Mk model and its
variants (Lewis 2001; Wright 2019), and continuous characters under Brownian motion (Felsenstein
1973; Parins-Fukuchi 2018; Álvarez-Carretero et al. 2019). Simulation studies have been instrumental
in comparing likelihood-based and parsimony methods for morphological data (Wright and Hillis 2014;
O'Reilly et al. 2016; Goloboff et al. 2018), but models of morphological evolution remain much
simpler than those for molecular data, and their performance is less well understood.

Morphological data sets differ from molecular alignments in several ways that matter for simulation.
First, characters are often not independent: they are coded from structures that share developmental
and functional pathways, which leads to correlated evolution among discrete characters and to
integration among continuous characters (Klingenberg 2008; Liu and Zhang 2026). Second, evolutionary
rates vary substantially among characters and among lineages (Harrison and Larsson 2015; Goloboff et
al. 2019), and different groups of characters may follow different rate patterns. Third, 
morphological matrices usually include only characters that are variable among the sampled taxa
(Lewis 2001),  contain much more missing data for fossil taxa than for extant taxa, and occationally
combine discrete and continuous characters.
General-purpose tools such as phytools (Revell 2012), geiger (Pennell et al. 2014) and
RevBayes (Höhna et al. 2016), as well as the recent R package MorphSim (Mulvey et al. 2026), can
simulate morphological characters, but they typically focus on a single data type or require users
to script these features themselves. A simple, standalone simulator that generates realistic
combined morphological data sets, ready for phylogenetic analysis, would therefore be useful.

Here, we present `msim`, a simulator of discrete and continuous morphological characters along
phylogenetic trees. Discrete characters evolve under continuous-time Markov models, with equal or
randomly drawn state frequencies or with a user-defined rate matrix, and pairs or triplets of binary
characters can evolve in a correlated manner. Continuous characters evolve under univariate or
multivariate Brownian motion, with correlations specified by a user-supplied matrix.
For both data types, rates can vary among characters and among branches, with branch rates shared
within user-defined partitions. `msim` also introduces missing data at different levels in fossil
and extant taxa, and writes the simulated matrix, the true tree and the fossil ages in a NEXUS file
that can be analysed directly in MrBayes (Ronquist et al. 2012a). Because it is written in C and has
no external dependencies, `msim` is fast and can be easily integrated into simulation pipelines (Barido-Sottani et al. 2020). In
the following sections, we describe the models implemented in `msim`, its command-line interface,
and several examples of its use.

## Character generation models

### Discrete characters

Discrete characters evolve along the branches of a phylogeny as continuous-time Markov chains
(CTMCs), each defined by a rate matrix $\mathbf{Q}$ and its stationary distribution
$\boldsymbol{\pi}$, from which the root state is drawn (Yang 2014). Only characters that are
variable across the tips are retained, consistent with standard empirical practice (Lewis 2001);
characters that are constant across the tips are re-simulated.

#### Independent characters of $k$ states

Under a generalisation of the Felsenstein (1981) model, here termed the Fkv model ("v" indicating
that only variable characters are retained), a character with $k$ states evolves as a CTMC with rate
matrix

$$\mathbf Q_1 = \beta \begin{pmatrix}
\cdot  & \pi_1  & \pi_2  & \cdots & \pi_{k-1} \\
\pi_0  & \cdot  & \pi_2  & \cdots & \pi_{k-1} \\
\pi_0  & \pi_1  & \cdot  & \cdots & \pi_{k-1} \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
\pi_0  & \pi_1  & \pi_2  & \cdots & \cdot
\end{pmatrix},$$

where rows and columns correspond to states $0, 1, \ldots, k-1$. That is, $q_{ij} = \beta \pi_j$ for
$i \neq j$, and the diagonal entries $q_{ii} = -\sum_{j \neq i} q_{ij}$ make each row sum to zero.
Here $\boldsymbol{\pi} = (\pi_0, \ldots, \pi_{k-1})$ is the vector of stationary frequencies, and
the scaling factor

$$\beta = \frac{1}{1 - \sum_i \pi_i^2}$$

normalises the expected substitution rate, $-\sum_i \pi_i q_{ii}$, to 1.

The Mkv model (Lewis 2001) is the special case with equal frequencies ($\pi_j = 1/k$), for which
$q_{ij} = 1/(k-1)$ for all $i \neq j$; with $k = 2$, it further reduces to the symmetric binary
model.

On a branch of length $t$, with base evolutionary rate $\mu$ and relative rate $r$ (§ Evolutionary
rate heterogeneity), the transition probabilities are

$$P_{ij}(r \mu t) = \pi_j + (\delta_{ij} - \pi_j)\thinspace e^{-\beta r \mu t},$$

where $\delta_{ij}$ is the Kronecker delta.

The stationary frequencies are either equal (Mkv) or drawn independently for each character from a
symmetric Dirichlet distribution with concentration parameter $\alpha_\pi$, which generates 
heterogeneity across characters.

#### Correlated binary characters (doublets and triplets)

To model pairs of binary characters whose evolution is correlated, we use a 4-state CTMC in which
the states correspond to the four combinations of two binary characters (00, 01, 10, 11) (Liu and
Zhang 2026). The rate matrix $\mathbf Q_2$ allows transitions only between states that differ in
exactly one binary digit, so that only one character changes at a time:

$$\mathbf Q_2 = \begin{pmatrix}
\cdot     & a\pi_{01} & b\pi_{10} & 0 \\
a\pi_{00} & \cdot     & 0         & c\pi_{11} \\
b\pi_{00} & 0         & \cdot     & d\pi_{11} \\
0         & c\pi_{01} & d\pi_{10} & \cdot
\end{pmatrix},$$

where rows and columns correspond to states 00, 01, 10 and 11, $(a, b, c, d)$ are the
exchangeability rates, and $(\pi_{00}, \pi_{01}, \pi_{10}, \pi_{11})$ are the stationary
frequencies. As before, the diagonal entries make each row sum to zero.

$\mathbf Q_2$ is a time-reversible special case of the dependent model of Pagel (1994), obtained by
imposing a single constraint on Pagel's eight free transition rates:

$$q_{00 \to 01} q_{01 \to 11} q_{11 \to 10} q_{10 \to 00} = q_{00 \to 10} q_{10 \to 11} q_{11 \to 01} q_{01 \to 00},$$

which is Kolmogorov's criterion for reversibility around the cycle 00 → 01 → 11 → 10 → 00 (Kelly
1979). As a result, the stationary frequencies can be specified directly.

For each doublet, the stationary frequencies are either equal or drawn from a symmetric Dirichlet
distribution (as for Fkv with parameter $\alpha_\pi$), and the exchangeability rates are drawn from
a separate symmetric distribution with parameter $\alpha_e$, generating heterogeneity across
doublets. $\mathbf Q_2$ is then rescaled so that the expected substitution rate per binary
character equals 1. Because each transition changes exactly one character, this is equivalent to
setting the expected rate of the 4-state chain, $-\sum_i \pi_i q_{ii}$, to 2. Evolution along each
branch is simulated using the jump chain, which alternates exponential waiting times with state
changes (Gillespie 1977; Yang 2014). The 4-state value at each tip is then decoded into a pair of
binary character states. Both binary characters must be variable across the tips; doublets that do
not satisfy this condition are re-simulated.

An analogous model, $\mathbf Q_3$, is defined for correlated triplets of binary characters, with 8
states, 8 stationary frequencies and 12 exchangeability rates (Liu and Zhang 2026). The allowed
transitions form a 3-dimensional cube: two states are connected if and only if they differ in
exactly one binary digit. Parameters are drawn and evolution is simulated as for doublets, except
that $\mathbf Q_3$ is rescaled so that the expected rate of the 8-state chain equals 3 (i.e., 1 per
binary character). All three decoded binary characters of each triplet must be variable across the
tips.

### Continuous characters

Continuous characters evolve under Brownian motion (BM; Felsenstein 1973). Along a branch of length
$t$, a character changes by a normally distributed amount with mean zero and variance $r \mu t$, 
where $\mu$ is the base evolutionary rate and $r$ is the relative rate of that character on that
branch (§ Evolutionary rate heterogeneity). 
Because BM has no stationary distribution and a different root value would only shift all tip values
of a character by the same constant, which affects neither the likelihood under BM nor the rescaled 
output, the root value is fixed at zero without loss of generality (Felsenstein 1973, 1985).

#### Independent characters

When characters evolve independently, the value of character $j$ at the descendant node $d$ of a
branch is drawn given its value at the ancestral node $a$ as

$$x_j(d) \sim \mathcal{N}\bigl(x_j(a), r_j \mu t\bigr),$$

where $r_j$ is the relative rate of character $j$ on the branch.

#### Correlated characters

When characters are correlated, the $p$ characters evolve under multivariate BM (Revell and Harmon
2008; Álvarez-Carretero et al. 2019) and are updated jointly on each branch:

$$\mathbf{x}(d) \sim \mathcal{N}_p\bigl(\mathbf{x}(a), \mathbf{V}\bigr), \qquad V_{jl} = \sqrt{r_j r_l}\thinspace \mu t R_{jl},$$

where $\mathbf{R}$ is a $p \times p$ correlation matrix (symmetric and positive definite, with unit
diagonal) describing the evolutionary correlations among characters. Each character thus retains its
own variance $r_j \mu t$, and the covariance between characters $j$ and $l$ is determined by their
correlation $R_{jl}$. On each branch, $\mathbf{V}$ is factorised by Cholesky decomposition,
$\mathbf{V} = \mathbf{C}\mathbf{C}^\top$, and the descendant values are drawn as
$\mathbf{x}(d) = \mathbf{x}(a) + \mathbf{C}\mathbf{z}$, where $\mathbf{z}$ is a vector of $p$
independent standard normal variates. Independent characters are the special case
$\mathbf{R} = \mathbf{I}$.

#### Correlation matrix

The correlation matrix $\mathbf{R}$ is supplied to `msim` as a file (option `-R`), so it can be
generated by any method. Common choices include random matrices from the LKJ distribution
(Lewandowski et al. 2009), whose single parameter $\eta$ controls how strongly the correlations are
concentrated around zero; matrices with a prescribed eigenvalue spectrum (Davies and Higham 2000),
which directly set the overall level of integration; block-structured matrices with stronger
correlations within than between modules, which represent modularity; and matrices estimated from
empirical morphometric data.

### Evolutionary rate heterogeneity

Both discrete and continuous characters allow evolutionary rates to vary among branches and among
characters. On branch $b$, the relative rate of character $j$ is the product of a branch component
and a character component,

$$r_j = \rho_{g,b} \gamma_j,$$

where $g$ is the rate partition that contains character $j$. For brevity, the branch index is
omitted from $r_j$ elsewhere in the text.

For variation among branches, characters are grouped into partitions. All characters within
partition $g$ share the same branch component $\rho_{g,b}$ on branch $b$, which is drawn
independently across partitions and across branches from a lognormal distribution with mean 1 and
variance $v$, as in uncorrelated relaxed-clock models (Drummond et al. 2006; Rannala and Yang 2007).

Setting $v = 0$ recovers the strict-clock model ($\rho_{g,b} = 1$ on all branches). At the other
extreme, when each character forms its own partition, every character evolves on the shared
topology but with its own effective branch lengths, $\rho_{g,b} t$. This resembles the
"no-common-mechanism" (NCM) model of Tuffley and Steel (1997), in which each character has its own
free branch lengths and under which maximum likelihood and maximum parsimony choose the same tree
for symmetric models of character change. The two models are not identical, however. In `msim`, the
character-specific branch lengths are random draws whose mean equals the branch lengths of the input
tree, so the characters still share some information about branch lengths, and this shared
information diminishes as $v$ increases. One partition per character combined with a large $v$
therefore generates data that approximate the NCM model.

For variation among characters, each character $j$ has a character component
$\gamma_j \sim \text{Gamma}(\alpha, \alpha)$, with mean 1 and variance $1/\alpha$ (Yang 1993), which
is drawn once and applied to all branches of the tree. Thus, characters with small $\gamma_j$ evolve
slowly and those with large $\gamma_j$ evolve fast throughout the tree.
In `msim`, setting $\alpha = 0$ switches off this component ($\gamma_j = 1$ for all characters).

In both character types, the relative rate $r_j$ multiplies the branch length. For discrete
characters, the transition probability matrix on a branch becomes $\mathbf{P}(r_j \mu t)$; for
continuous characters, the BM variance becomes $r_j \mu t$ for independent characters and
$V_{jl} = \sqrt{r_j r_l}\thinspace \mu t R_{jl}$ for correlated characters.


## Command-line Arguments

Compile the C source files from `src/` to create the `msim` executable:

```sh
gcc -o msim *.c -lm
```

The program reads one or more rooted trees in Newick format and writes the simulated character
matrix and trees in NEXUS format (Maddison et al. 1997) for MrBayes (Ronquist et al. 2012a):

```sh
./msim -i <input.tre> -o <output.nex> [options]
```

The command-line options are listed in Table 1. The `-c` and `-d` options each take one argument of
seven space-separated values, which must be enclosed in quotes (single or double) so the shell
passes it as a single string; the values are defined in Table 2.

**Table 1.** Command-line options of `msim`.

| Option | Argument | Description |
| :--- | :--- | :--- |
| `-i` | file | Input rooted tree(s) in Newick format |
| `-o` | file | Output file in NEXUS/MrBayes format |
| `-c` | `7 values` | Simulate continuous characters under Brownian motion (see Table 2) |
| `-d` | `7 values` | Simulate discrete characters under a Markov model (see Table 2) |
| `-R` | file | Correlation matrix for continuous characters (if unspecified: independent) |
| `-Q` | file | User-defined rate matrix for discrete characters; overrides `-e` and `-f` |
| `-e` | alpha | Concentration parameter $\alpha_e$ for exchangeability rates in $\mathbf{Q}$ (default: 1.0) |
| `-f` | alpha | Dirichlet concentration parameter $\alpha_\pi$ for state frequencies in $\mathbf{Q}$ (default: equal frequencies) |
| `-s` | integer | Random number seed (default: time-based) |
| `-h` | — | Print help and exit |

**Table 2.** Values in the argument strings of `-c` (continuous) and `-d` (discrete) in order.

| Value | Used by | Description |
| :--- | :---: | :--- |
| `nChar` | both | Number of characters $p$ |
| `nPart` | both | Number of partitions ($\le p$) |
| `scale` | `-c` | Output scaling: 1 = rescale to [0, 1]; 2 = standardise (mean 0, SD 1); other = unscaled |
| `nState`| `-d` | Character type: 2–10 = independent $k$-state; `-2` = correlated binary doublet; `-3` = correlated binary triplet |
| `alpha` | both | Shape $\alpha$ of the gamma character rates $\gamma_j$ (0 = no variation among characters) |
| `cRate` | both | Base evolutionary rate $\mu$ per characters |
| `rrVar` | both | Variance $v$ of the lognormal branch rates $\rho_{g,b}$ (0 = strict clock) |
| `pMiss` | both | Proportion of missing data in fossil taxa (extant taxa: one-fifth of this value) |


## Examples

The input tree must be a rooted time tree, with branch lengths in units of time. Tips whose age is
greater than zero (i.e., tips that do not reach the present) are treated as fossil taxa, and the
other tips as extant taxa; an ultrametric tree therefore contains only extant taxa.  If the input
file contains several trees, each tree is simulated in turn with the same settings, and a complete
NEXUS data set is written for each tree to the same output file.

By default, `msim` uses a time-based random seed; add `-s <int>` to the arguments to make a
simulation reproducible.

### Case 1: binary discrete characters evolving under a single rate

```sh
./msim -i input.tre -o data.nex -d "20 1 2 0 1.0 0 0"
```

This command simulates 20 independent binary characters under the Mkv model. The state frequencies
are equal because `-f` is not given. All characters form a single partition and follow the same
branch rates. The base rate is $\mu = 1$ per unit of branch length. There is no rate variation among
characters ($\alpha = 0$) or among branches ($v = 0$), so the characters evolve under a strict
clock. There is no missing data.

### Case 2: 3-state ordered characters with variable rates among characters

```sh
./msim -i input.tre -o data.nex -d "20 1 3 0.8 1.0 0 0" -Q mat.txt
```

The $\mathbf{Q}$ matrix in `mat.txt` is

```text
-1   1   0
 1  -2   1
 0   1  -1
```

It allows changes only between adjacent states (0 ↔ 1 ↔ 2), so a character must pass through state 1
to go between states 0 and 2. `msim` computes the stationary frequencies from the matrix and
rescales it to a mean rate of 1, so only the relative rates matter. With this symmetric matrix, the
state frequencies are equal.

The relative rate of each character, $\gamma_j$, is drawn from a Gamma(0.8, 0.8) distribution
($\alpha = 0.8$), which has mean 1 and variance 1/0.8 = 1.25. Because the shape is below 1, the
distribution is L-shaped, meaning many characters evolve slowly and a few evolve fast. For each
character, the relative rate multiplies the branch lengths across the whole tree, so the average
rate stays at 1. Other settings are as in Case 1: a single rate partition, a strict clock, and no
missing data.

### Case 3: correlated binary characters with heterogeneous clock rates

```sh
./msim -i input.tre -o data.nex -d "20 2 -2 0 1.0 4.0 0.5" -e 1.0 -f 1.0
```

This command simulates 20 binary characters, grouped into 10 correlated pairs (doublets) of adjacent
characters. Each pair evolves jointly as one four-state character (00, 01, 10, 11), where only one
character of a pair can change at a time (no direct 00 ↔ 11 or 01 ↔ 10 changes). For each pair, the
exchangeability rates $(a, b, c, d)$ are drawn from a symmetric Dirichlet(1, 1, 1, 1) distribution
($\alpha_e = 1$), and the frequencies of the four joint states are also drawn from a symmetric
Dirichlet(1, 1, 1, 1) distribution ($\alpha_\pi = 1$). The $\mathbf Q_2$ matrix is rescaled to a
mean rate of 2 for the pair, that is, 1 per character.

The characters are split into two partitions of 10 characters (5 pairs) each. On each branch, the
relative rate $\rho_{g,b}$ is drawn from a lognormal distribution with mean 1 and variance $v = 4$,
independently for the two partitions, so the branch rates are heterogeneous (a relaxed clock) and
differ between partitions. There is no further rate variation among characters ($\alpha = 0$), and
the base rate is $\mu = 1$. On average, half of the states are missing in fossil taxa and 10% in
extant taxa.

To simulate correlated triplets instead, set `nState` to `-3`. It is recommanded to choose `nChar`
as a multiple of 3 so that all triplets are complete.  Instead of drawing the rates at random, a
user-defined $4 \times 4$ rate matrix (or $8 \times 8$ for triplets) can be supplied with `-Q`, 
with rows and columns ordered as 00, 01, 10, 11 (or 000, 001, …, 111). `msim` then computes its
stationary frequencies, rescales it to a mean rate of 2 (or 3), and uses it for all doublets (or
triplets).

### Case 4: independent continuous characters evolving under a single rate

```sh
./msim -i input.tre -o data.nex -c "20 1 0 0 1.0 0 0"
```

This command simulates 20 continuous characters evolving along the tree under Brownian motion,
starting from a value of 0 at the root. Because `-R` is not given, the characters are independent
($\mathbf{R} = \mathbf{I}$). All characters form a single partition with relative branch rates of 1
($v = 0$), there is no rate variation among characters ($\alpha = 0$), and the base rate is
$\mu = 1$. The simulated characters are unscaled (`scale` = 0) and there is no missing data.

### Case 5: correlated continuous characters with heterogeneous clock rates

```sh
./msim -i input.tre -o data.nex -c "20 2 1 0 1.0 4.0 0.3" -R cor.txt
```

The $20 \times 20$ correlation matrix is specified in `cor.txt` (Supplementary Material). It must be
symmetric and positive definite, with diagonal elements equal to 1 and off-diagonal elements between
$-1$ and 1.

Characters evolve under multivariate Brownian motion, so the variance accumulated along a branch is
the product of the branch length, the base rate ($\mu = 1$), and the relative rate of the branch for
the partition of that character, and the covariance between two characters is further multiplied by
their correlation. The characters are split into two partitions of 10 characters each. As in Case 3,
the relative rate of each branch is drawn from a lognormal distribution with mean 1 and variance
$v = 4$, independently for the two partitions.

After the simulation, each character is rescaled across the taxa to the range [0, 1] (`scale` = 1),
which puts all characters on a common scale. Rescaling is a linear transformation and does not
change the relative positions of the taxa for a character. Alternatively, setting `scale` to 2
standardises each character to mean 0 and standard deviation 1 across the taxa. After the
rescaling, values are randomly replaced by `?` with probability 0.3 for fossil taxa and
0.3/5 = 0.06 for extant taxa.

### Case 6: combined discrete and continuous characters

```sh
./msim -i input.tre -o data.nex \
       -c "20  4  0 0.6 0.5 2.0 0.3" -R cor.txt \
       -d "20 10 -2 1.0 1.0 4.0 0.5" -f 1.0 \
       -s 12345
```

This command simulates a combined data matrix of 20 continuous and 20 discrete characters on the
same tree. The `-c` and `-d` settings are independent of each other, so each data type has its own
rates and missing data.

The continuous characters are correlated through the $20 \times 20$ correlation matrix in `cor.txt`
(see Case 5). They are split into four partitions of five characters each. Each branch has a
relative rate drawn independently for each partition from a lognormal distribution with mean 1 and
variance $v = 2$, and the base rate is $\mu = 0.5$. In addition, the relative rate of each character
is drawn from a Gamma(0.6, 0.6) distribution ($\alpha = 0.6$), so some characters evolve much faster
than others. The values are not rescaled (`scale` = 0), and missing data are as in Case 5.

The discrete characters are 10 correlated binary pairs (doublets), with the stationary frequencies
and exchangeability rates of $\mathbf Q_2$ drawn as in Case 3. There are 10 partitions, so each
pair has its own branch rates, drawn from a lognormal distribution with mean 1 and variance $v = 4$.
The base rate is $\mu = 1$, and the relative rate of each pair is drawn from a Gamma(1, 1)
distribution ($\alpha = 1$). Missing data are as in Case 3.

The output is a single NEXUS file in which the 20 continuous characters (columns 1–20) are followed
by the 20 discrete characters (columns 21–40). It can be analysed directly in MrBayes as a mixed
data set (Figure 1). A fixed seed (`-s 12345`) is used, so that the data set shown in Figure 1 can 
be reproduced (Supplementary Material).


**Figure 1.** Example simulation for Case 6. (a) The true (rooted) tree used for the simulation;
(b) the simulated data matrix in NEXUS format, containing both continuous and discrete characters;
(c) the tree estimated from these data with MrBayes, which is unrooted because a non-clock analysis
was preformed. The complete data set and commands are provided in the Supplementary Material.


## Discussion

While our implementation demonstrates the viability of the simulator, transitioning academic
prototypes into production-grade software is constrained by well-documented tension between rapid
scientific publishing and thorough software engineering (Darriba et al., 2018). As highlighted by
Darriba et al. (2018), scientific programs developed under typical academic constraints -- such as
high personnel turnover and scarce maintenance funding —- are particularly vulnerable to technical
debt and subtle implementation defects that can compromise long-term sustainability.
Although we prioritized a modular architecture over exhaustive feature complexity to mitigate these
risks, we recognize that substantial work remains both in expanding model coverage and in rigorous
software hardening.

The program incorporates almost common morphological models, such as Mk, BM and rate-heterogeneity. Although these models have been implemented in some existing programs (Revell 2012, Pennell et al. 2014, Höhna et al. 2016, Mulvey et al. 2026), `msim` integrates different data types and expands to include more models such as Fk and combined state matrices, yet further models still need to be included. Logical dependence — where the states of sub‑characters (secondary characters) depend on the absence of the primary characters — is pervasive in morphological data, but its analysis remains fraught with difficulties (Maddison 1993). Simões (2023) simulated logical dependence by recoding the states of sub‑characters to the gap symbol ‘-’; this may be the first such attempt, but this artificial dependence is less rigorous. Tovasov (2019, 2023) has proposed the embedded dependency (ED) model and structured Markov models (SMMs) for analyzing logical dependence. These models require an embedded substitution matrix for logically dependent characters, so a clear description of relationships defined by users is critical. Dollo’s model and the Ornstein–Uhlenbeck process are also widely used for morphological data. A substitution matrix in a Markov chain with a small birth rate and a large death rate can be similar to the core pattern of Dollo’s law: rare gain and frequent loss, with regain after loss being effectively negligible (Gould 1970; Nicholls and Gray 2006). Both models have been used to simulate data in several existing programs and softwares (Kelly et al. 2023; Guillerme 2024; Revell 2024). These two models would be excellent additions to `msim`.

Currently, our simulator is implemented exclusively as a command-line interface, a design choice
that prioritises computational efficiency, scriptability, and seamless integration into automated, 
high-performance computing pipelines. While graphical user interfaces significantly lower the
barrier to entry for empirical researchers and facilitate interactive parameter exploration or
teaching, they introduce substantial maintenance overhead and cross-platform dependencies. To
bridge the gap between accessibility and reproducibility in future releases, we aim to provide
lightweight bindings for high-level scripting environments such as R, enabling seamless integration
with established phylogenetic processing packages without compromising the performance or
maintainability of the core engine.
The single output format is another limitations, so we plan to support more comprehensive output formats for broader users.

In conclusion, although plenty of aspects remain to be improved, `msim` meets the requirements of most morphological simulations with easy operation and may serve as a useful tool to test new models or algorithms and evaluate the effects of assumption violations.


## References

Gould S J. 1970. Dollo on Dollo's law: irreversibility and the status of evolutionary laws. Journal of the History of Biology 3(2):189-212.

Nicholls, G. K., & Gray, R. D. 2006. Quantifying uncertainty in a stochastic Dollo model of vocabulary evolution. Phylogenetic methods and the prehistory of languages. 161-172.

Maddison, W. P. 1993. Missing data versus missing characters in phylogenetic analysis. Systematic Biology 42(4):576-581.

Simões, T. R., Vernygora, O. V., De Medeiros, B. A., & Wright, A. M. 2023. Handling logical character dependency in phylogenetic inference: extensive performance testing of assumptions and solutions using simulated and empirical data. Systematic biology 72(3):662-680.

Tarasov, S. 2019. Integration of anatomy ontologies and evo-devo using structured Markov models suggests a new framework for modeling discrete phenotypic traits. Systematic biology 68(5):698-716.

Tarasov, S. 2023. New phylogenetic Markov models for inapplicable morphological characters. Systematic biology 72(3):681-693.

Kelly, L. J., Nicholls, G. K., Ryder, R. J., & Welch, D. 2023. TraitLab: a Matlab package for fitting and simulating binary tree-like data. arXiv preprint arXiv:2308.09060.

Guillerme, T. 2024. treats: A modular R package for simulating trees and traits. Methods in Ecology and Evolution 15(4):647-656.

Revell, L. J. 2024. phytools 2.0: an updated R ecosystem for phylogenetic comparative methods (and other things). PeerJ 12, e16505.

Barido-Sottani, J., Saupe, E. E., Smiley, T. M., Soul, L. C., Wright, A. M., & Warnock, R. C. 2020. Seven rules for simulations in paleobiology. Paleobiology 46(4):435-444.


Álvarez-Carretero S., Goswami A., Yang Z., dos Reis M. 2019. Bayesian estimation of species
divergence times using correlated quantitative characters. Systematic Biology 68:967–986.

Darriba D., Flouri T., Stamatakis A. 2018. The state of software for evolutionary biology. Molecular
Biology and Evolution 35:1037–1046.

Davies P.I., Higham N.J. 2000. Numerically stable generation of correlation matrices and their
factors. BIT Numerical Mathematics 40:640–651.

Drummond A.J., Ho S.Y.W., Phillips M.J., Rambaut A. 2006. Relaxed phylogenetics and dating with
confidence. PLoS Biology 4:e88.

Felsenstein J. 1973. Maximum-likelihood estimation of evolutionary trees from continuous characters.
American Journal of Human Genetics 25:471–492.

Felsenstein J. 1981. Evolutionary trees from DNA sequences: a maximum likelihood approach. Journal
of Molecular Evolution 17:368–376.

Felsenstein J. 1985. Phylogenies and the comparative method. The American Naturalist 125:1–15.

Fletcher W., Yang Z. 2009. INDELible: a flexible simulator of biological sequence evolution.
Molecular Biology and Evolution 26:1879–1888.

Gillespie D.T. 1977. Exact stochastic simulation of coupled chemical reactions. The Journal of
Physical Chemistry 81:2340–2361.

Goloboff P.A., Pittman M., Pol D., Xu X. 2019. Morphological data sets fit a common mechanism much
more poorly than DNA sequences and call into question the Mkv model. Systematic Biology 68:494–504.

Goloboff P.A., Torres A., Arias J.S. 2018. Weighted parsimony outperforms other methods of
phylogenetic inference under models appropriate for morphology. Cladistics 34:407–437.

Harrison L.B., Larsson H.C.E. 2015. Among-character rate variation distributions in phylogenetic
analysis of discrete morphological characters. Systematic Biology 64:307–324.

Höhna S., Landis M.J., Heath T.A., Boussau B., Lartillot N., Moore B.R., Huelsenbeck J.P., Ronquist
F. 2016. RevBayes: Bayesian phylogenetic inference using graphical models and an interactive
model-specification language. Systematic Biology 65:726–736.

Kelly F.P. 1979. Reversibility and stochastic networks. Chichester: Wiley.

Klingenberg C.P. 2008. Morphological integration and developmental modularity. Annual Review of
Ecology, Evolution, and Systematics 39:115–132.

Lewandowski D., Kurowicka D., Joe H. 2009. Generating random correlation matrices based on vines and
extended onion method. Journal of Multivariate Analysis 100:1989–2001.

Lewis P.O. 2001. A likelihood approach to estimating phylogeny from discrete morphological character
data. Systematic Biology 50:913–925.

Liu X., Zhang C. 2026. Bayesian inference of phylogenetic trees is not misled by correlated discrete
morphological characters. Paleobiology 52:80–88.

Maddison D.R., Swofford D.L., Maddison W.P. 1997. NEXUS: an extensible file format for systematic
information. Systematic Biology 46:590–621.

Mulvey L.P.A., Brandler T., Capobianco A., Warnock R.C.M., Barido-Sottani J. 2026. MorphSim: an R
package for simulating discrete morphological data. Methods in Ecology and Evolution 17:2018–2027.

O'Reilly J.E., Puttick M.N., Parry L., Tanner A.R., Tarver J.E., Fleming J., Pisani D., Donoghue
P.C.J. 2016. Bayesian methods outperform parsimony but at the expense of precision in the estimation
of phylogeny from discrete morphological data. Biology Letters 12:20160081.

Pagel M. 1994. Detecting correlated evolution on phylogenies: a general method for the comparative
analysis of discrete characters. Proceedings of the Royal Society B: Biological Sciences 255:37–45.

Parins-Fukuchi C. 2018. Use of continuous traits can improve morphological phylogenetics. Systematic
Biology 67:328–339.

Pennell M.W., Eastman J.M., Slater G.J., Brown J.W., Uyeda J.C., FitzJohn R.G., Alfaro M.E., Harmon
L.J. 2014. geiger v2.0: an expanded suite of methods for fitting macroevolutionary models to
phylogenetic trees. Bioinformatics 30:2216–2218.

Rambaut A., Grassly N.C. 1997. Seq-Gen: an application for the Monte Carlo simulation of DNA
sequence evolution along phylogenetic trees. Computer Applications in the Biosciences 13:235–238.

Rannala B., Yang Z. 2007. Inferring speciation times under an episodic molecular clock. Systematic
Biology 56:453–466.

Revell L.J. 2012. phytools: an R package for phylogenetic comparative biology (and other things).
Methods in Ecology and Evolution 3:217–223.

Revell L.J., Harmon L.J. 2008. Testing quantitative genetic hypotheses about the evolutionary rate
matrix for continuous characters. Evolutionary Ecology Research 10:311–331.

Ronquist F., Teslenko M., van der Mark P., Ayres D.L., Darling A., Höhna S., Larget B., Liu L.,
Suchard M.A., Huelsenbeck J.P. 2012a. MrBayes 3.2: efficient Bayesian phylogenetic inference and
model choice across a large model space. Systematic Biology 61:539–542.

Ronquist F., Klopfstein S., Vilhelmsen L., Schulmeister S., Murray D.L., Rasnitsyn A.P. 2012b. A
total-evidence approach to dating with fossils, applied to the early radiation of the Hymenoptera.
Systematic Biology 61:973–999.

Tuffley C., Steel M. 1997. Links between maximum likelihood and maximum parsimony under a simple
model of site substitution. Bulletin of Mathematical Biology 59:581–607.

Wright A.M. 2019. A systematist's guide to estimating Bayesian phylogenies from morphological
data. Insect Systematics and Diversity 3:2.

Wright A.M., Hillis D.M. 2014. Bayesian analysis using a simple likelihood model outperforms
parsimony for estimation of phylogeny from discrete morphological data. PLoS ONE 9:e109210.

Yang Z. 1993. Maximum-likelihood estimation of phylogeny from DNA sequences when substitution rates
differ over sites. Molecular Biology and Evolution 10:1396–1401.

Yang Z. 2014. Molecular Evolution: A Statistical Approach. Oxford: Oxford University Press.

Zhang C., Stadler T., Klopfstein S., Heath T.A., Ronquist F. 2016. Total-evidence dating under the
fossilized birth–death process. Systematic Biology 65:228–249.
