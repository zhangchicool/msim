
# msim: A Simulator for Discrete and Continuous Morphological Evolution

**Xueer Liu**<sup>1,2</sup> and **Chi Zhang**<sup>1,2</sup>

<sup>1</sup> Key Laboratory of Vertebrate Evolution and Human Origins, Institute of Vertebrate Paleontology and Paleoanthropology, Chinese Academy of Sciences, Beijing 100044, China  
<sup>2</sup> University of Chinese Academy of Sciences, Beijing 101408, China

**Keywords:** morphology, simulation

**Corresponding author:** Chi Zhang  
**Email:** zhangchi@ivpp.ac.cn

## Introduction

Simulation is usually used to validate the usability about the new theory or program as well as to compare different methods especially evaluate their robustness under violated assumptions. There are many well-established models used to analyse the molecular phylogeny, however, it is still limited for morphological data. For method designers, it is useful to verify their theories and models under complex simulations.

Discrete characters 特点


Continuous characters 特点


## Character generation models

Mkv() which assumes consistent rate between character states is the basic model in our simulations, the extension of Mkv called Fkv() relaxes the rate between character states which has shown its estimation robustness on tree topology and branch length (). However, it is not the case in this article.

### Discrete characters

Discrete characters are modelled as continuous-time Markov chains (CTMCs) evolving along the branches of a phylogeny. Each character is characterised by a rate matrix **Q** and a stationary distribution **π** from which the root state is drawn (Yang 2014: §12.5.4). Only characters that are variable across the tips are retained, consistent with standard empirical practice (Lewis 2001). In the homogeneous-rate (strict-clock) case, all characters share the same branch-length scaling; branch rate heterogeneity is introduced separately (§ Evolutionary rate heterogeneity).

#### Independent characters of k states

Under the Mk model (Lewis 2001), a character with $k$ states evolves as a CTMC with equal exchangeability rates. The stationary frequencies $\boldsymbol{\pi} = (\pi_1, \ldots, \pi_k)$ are arbitrary and may be fixed at $1/k$ or drawn from a symmetric Dirichlet distribution with shape parameter alpha whose number excess 1 means weak correlated or heterogeneity and less than 1 means strong correlation or rate variation between characters(concentration parameter $\alpha$). The rate matrix is standardised so that the expected number of substitutions per unit time equals 1 under the stationary distribution. The transition probability matrix over branch length $t$ and base clock rate $\mu$ is:

$$P(\mu t)_{ij} = \pi_j + (\delta_{ij} - \pi_j)\,e^{-\beta \mu t}, \qquad \beta = \frac{1}{1 - \sum_i \pi_i^2}$$

where $\delta_{ij}$ is the Kronecker delta. In the simplest case ($k=2$, equal frequencies), this reduces to the standard binary symmetric model. Characters evolve independently under this model.

#### Correlated binary characters (doublet or triplet)

To simulate pairs of binary characters that share a common evolutionary history, we employed a 4-state CTMC in which the four states correspond to the four combinations of two binary characters (00, 01, 10, 11). The rate matrix $Q_2$ allows transitions only between states that differ in exactly one binary digit:

$$Q_2 = \begin{pmatrix}
\cdot & a\pi_2 & b\pi_3 & 0 \\
a\pi_1 & \cdot & 0 & c\pi_4 \\
b\pi_1 & 0 & \cdot & d\pi_4 \\
0 & c\pi_2 & d\pi_3 & \cdot
\end{pmatrix}$$

where $\{a, b, c, d\}$ are exchangeable rates and $\{\pi_1, \pi_2, \pi_3, \pi_4\}$ are stationary frequencies. For each doublet, both the exchangeable rates and stationary frequencies are drawn independently from a symmetric Dirichlet distribution (concentration parameter $\alpha$), generating heterogeneity across doublets. The matrix $Q_2$ is rescaled so that the per-character average substitution rate equals 1 (equivalently, the average rate of the 4-state chain equals 2). Evolution on each branch is simulated via the jump chain. The resulting 4-state tip state is then decoded back to a pair of binary character states. Both decoded binary characters are required to be variable across the tips; doublets not satisfying this condition are re-simulated.

An analogous model $Q_3$ is defined for correlated triplets of binary characters, with 8 states and 12 exchangeable rates. The graph of allowed transitions is the 3-dimensional hypercube (states connected if they differ in exactly one bit). $Q_3$ is rescaled so that the per-character average rate equals 1 (equivalently, the average rate of the 8-state chain equals 3). Both decoded binary characters for each triplet must be variable at the tips.


### Continuous characters

Continuous characters are modelled under Brownian motion (BM; Felsenstein 1973). The root character value is initialised to zero. On each branch of length $t$ with base clock rate $\mu$ and branch-specific relative rate $r$ (§ Evolutionary rate heterogeneity), the descendant character value is drawn from a normal distribution centred on the ancestral value with variance $r \cdot \mu \cdot t$. When $r = 1$ (strict clock), this simplifies to variance $\mu \cdot t$.

#### Independent traits

When characters evolve independently, each character $j$ is updated as

$$x_j(\text{j}) \sim \mathcal{N}\!\bigl(x_j(\text{i}),\; r_j \cdot \mu \cdot t\bigr)$$

where $r_j$ is the branch-specific relative rate for character $j$.

#### Correlated traits

When characters are correlated, all $p$ characters are updated jointly on each branch using a multivariate normal draw:

$$\mathbf{x}(\text{j}) \sim \text{MVN}\!\bigl(\mathbf{x}(\text{i}),\; \mathbf{V}\bigr), \qquad V_{ij} = \mu \cdot t\,\sqrt{r_i}\,R_{ij}\,\sqrt{r_j}$$

where **R** is a $p \times p$ correlation matrix describing among-character covariance, and $r_i, r_j$ denote the branch-specific relative rates for characters $i$ and $j$ (equal within a partition, see § Evolutionary rate heterogeneity). The Cholesky decomposition of **V** is computed at each node.

#### Correlation matrix

The correlation matrix **R** was constructed using the factor analysis model:

$$\Sigma = \mathbf{L}\mathbf{L}^\top + \Psi$$

where **L** is a $p \times k$ loadings matrix with entries drawn independently from $\mathcal{N}(0, 1)$, $k$ is the number of latent factors, and $\Psi = \text{diag}(\psi)$ is the uniqueness matrix. The covariance matrix $\Sigma$ is standardised to unit diagonal to obtain **R**. This construction imposes a realistic latent-factor structure in which $p$ observed traits are driven by $k$ underlying axes of variation, as commonly assumed in morphological integration studies. Tucker et al. (1969) is the standard reference for this approach to generating structured correlation matrices in simulation studies.


### Evolutionary rate heterogeneity

Both discrete and continuous characters support branch rate heterogeneity through a shared relative-rate model. Each branch is assigned an independent relative rate $r$ drawn from a lognormal distribution with mean 1 and variance $v$:

$$\ln r \sim \mathcal{N}\!\left(-\tfrac{\sigma^2}{2},\;\sigma^2\right), \qquad \sigma^2 = \log(v+1)$$

Characters are grouped into rate partitions: all characters within a partition share the same relative rate $r$ on each branch, but rates are drawn independently across partitions and across branches. Equivalently, for partition $p$ and branch $b$, the rate $r_{p,b}$ is drawn once independently. When each character forms its own partition (one partition per character), the model is equivalent to the "no-common-mechanism" (NCM) model of Tuffley & Steel (1997), under which characters carry no shared information about branch lengths. Setting $v = 0$ recovers the strict-clock model (all relative rates equal 1.0).

In both character types, the relative rate $r$ multiplies the effective branch length. For discrete characters, the transition probability on a branch becomes $P(r \cdot \mu t)$; for continuous characters, the BM variance becomes $r \cdot \mu \cdot t$ for independent traits and $V_{ij} = \mu \cdot t\,\sqrt{r_i}\,R_{ij}\,\sqrt{r_j}$ for correlated traits.

---

## Command-line Arguments

Compile the C source files from `src/` to create the `msim` executable:

```sh
gcc -o msim *.c -lm
```

The program reads one or more rooted trees in Newick format and writes the simulated character matrix and trees in NEXUS/MrBayes format:

```sh
./msim -i <input.tre> -o <output.nex> [options]
```

The command-line options are listed in Table 1. The `-c` and `-d` options each take one argument of seven space-separated values, which must be enclosed in quotes (single or double) so the shell passes it as a single string; the values are defined in Table 2.

**Table 1.** Command-line options of `msim`.

| Option | Argument | Description |
| :--- | :--- | :--- |
| `-i` | file | Input rooted tree(s) in Newick format |
| `-o` | file | Output file in NEXUS/MrBayes format |
| `-c` | `7 values` | Simulate continuous characters under Brownian motion (see Table 2) |
| `-d` | `7 values` | Simulate discrete characters under a Markov model (see Table 2) |
| `-R` | file | Correlation matrix for continuous characters (if unspecified: independent) |
| `-Q` | file | User-defined rate matrix for discrete characters; overrides `-e` and `-f` |
| `-e` | alpha | Dirichlet alpha for exchangeable rates in Q (default: 1.0) |
| `-f` | alpha | Dirichlet alpha for state frequencies in Q (default: equal frequencies) |
| `-s` | integer | Random number seed (default: time-based) |
| `-h` | — | Print help and exit |

**Table 2.** Values in the argument strings of `-c` (continuous) and `-d` (discrete) in order.

| Value | Used by | Description |
| :--- | :---: | :--- |
| `nChar` | both | Number of characters |
| `nPart` | both | Number of partitions (branch rates shared within, independent across partitions) |
| `scale` | `-c` | Output scaling: 1 = rescale to [0, 1]; 2 = standardize (mean 0, sd 1); other = unscaled |
| `nState`| `-d` | Character type: 2–10 = independent *k*-state; −2 = correlated binary doublet; −3 = correlated binary triplet |
| `alpha` | both | Shape of the gamma relative rates among characters (0 = no variation) |
| `cRate` | both | Base evolutionary (clock) rate |
| `rrVar` | both | Variance of lognormal relative rates among branches (0 = strict clock) |
| `pMiss` | both | Proportion of missing data in fossil taxa (extant taxa: one-fifth of this value) |


## Examples

The examples below use the time-based random seed (default); add `-s <int>` to the arguments to make it reproducible.

### Case 1: binary discrete characters evolving under a single rate

```sh
./msim -i input.tre -o data.nex -d "20 1 2 0 1.0 0 0"
```

This command simulates 20 independent binary characters under the Mkv model.
The state frequencies are equal because `-f` is not given.  
All characters form a single partition and they follow the same branch rates.
The base rate is 1.0 per unit of branch length. 
There is no rate variation among characters or among branches, so the characters evolve under a strict clock.
There is no missing data.

### Case 2: 3-state ordered characters with variable rates

```sh
./msim -i input.tre -o data.nex -d "20 1 3 0.8 1.0 0 0" -Q mat.txt
```

The Q matrix in `mat.txt` is

```text
-1   1   0
 1  -2   1
 0   1  -1
```

It allows changes only between adjacent states (0 ↔ 1 ↔ 2), so a character must pass through state 1 to go between states 0 and 2. 
The matrix is rescaled to a mean rate of 1.0 in the code, so only the relative rates matter. 
With this symmetric matrix, the state frequencies are equal.

The relative rate of each character is drawn from a Gamma(0.8, 0.8) distribution, which has mean 1.0 and variance 1.0/0.8 = 1.25. Because the shape is below 1.0, the distribution is L-shaped, meaning many characters evolve slowly and a few evolve fast. 
For each character, the relative rate multiplies the branch lengths across the whole tree, so the average rate stays at 1.0. 
Other settings are as in Case 1: a single rate partition, a strict clock, and no missing data.

### Case 3: correlated binary characters evolving under heterogeneous rates

```sh
./msim -i input.tre -o data.nex -d "20 2 -2 0 1.0 4.0 0.5" -e 1.0 -f 1.0
```

This command simulates 20 binary characters, they are grouped into 10 correlated pairs (doublets) of adjacent characters. 
Each pair evolves jointly as one four-state character (00, 01, 10, 11), where only one character of a pair can change at a time (no direct 00 ↔ 11 or 01 ↔ 10 changes). 
For each pair, the exchangeable rates (*a*, *b*, *c*, *d*) are drawn from a symmetric Dirichlet(1, 1, 1, 1) distribution, and the frequencies of the four joint states also from a symmetric Dirichlet(1, 1, 1, 1) distribution.
The Q matrix is rescaled to a mean rate of 2.0 for the pair, that is, 1.0 per character.

The characters are split into two partitions of 10 characters (5 pairs) each.
Each branch has a relative rate drawn from a lognormal distribution with mean 1.0 and variance 4.0, drawn independently for the two partitions, so the branch rates are heterogeneous (a relaxed clock) and differ between partitions.
There is no futher rate variation among characters and the base rate is 1.0.
About half of the states are missing in fossil taxa and about 10% in extant taxa.

### Case 4: independent continuous characters evolving under a single rate

```sh
./msim -i input.tre -o data.nex -c "20 1 0 0 1.0 0 0"
```

This command simulates 20 continuous characters evolving along the tree under Brownian motion, starting from a value of 0 at the root.
Because `-R` is not given, the characters are independent (the correlation matrix is the identity matrix).
All characters form a single partition and they follow the same branch rates of 1.0.
The simulated traits are unscaled and there is no missing data.

### Case 5: correlated continuous characters with heterogeneous rates

```sh
./msim -i input.tre -o data.nex -c "20 2 1 0 1.0 4.0 0.3" -R cor.txt
```

The 20 by 20 correlation matrix is specified in `cor.txt`. It must be symmetric, with diagonal elements equal to 1 and off-diagonal elements between −1 and 1.

Characters evolve under multivariate Brownian motion, so the variance accumulated along a branch is the product of the branch length, the base rate (1.0), and the relative rate of the branch, and the covariance between two characters is further multiplied by their correlation.
The characters are split into two partitions of 10 characters each.
As in Case 3, each branch has a relative rate drawn from a lognormal distribution with mean 1.0 and variance 4.0, drawn independently for the two partitions.

After the simulation, each character is rescaled across the taxa to the range [0, 1], which puts all characters on a common scale. Rescaling is a linear transformation and does not change the relative positions of the taxa for a character.
After the rescaling, values are randomly replaced by `?` with probability 0.3 for fossil taxa and 0.3/5 = 0.06 for extant taxa.

### Case 6: combined discrete and continuous characters

```sh
./msim -i input.tre -o data.nex \
       -c "20  4  0 0.6 2.0 2.0 0.3" -R cor.txt \
       -d "20 10 -2 1.0 1.0 4.0 0.5" -f 1.0
```

This command simulates a combined data matrix of 20 continuous and 20 discrete characters on the same tree. The `-c` and `-d` settings are independent of each other, so each data type has its own rates and missing data.

The continuous characters are correlated through the 20 by 20 correlation matrix in `cor.txt` (see Case 5). They are split into four partitions of five characters each. Each branch has a relative rate drawn independently for each partition from a lognormal distribution with mean 1.0 and variance 2.0, and the base rate is 2.0. In addition, the relative rate of each character is drawn from a Gamma(0.6, 0.6) distribution, so some characters evolve much faster than others. The values are not rescaled.

The discrete characters are 10 correlated binary pairs (doublets), with elements in the Q matrix drawn as in Case 3. There are 10 partitions, so each pair has its own branch rates, drawn from a lognormal distribution with mean 1.0 and variance 4.0. The base rate is 1.0, and the relative rate of each character is drawn from a Gamma(1, 1) distribution.

The output is a single NEXUS file in which the 20 continuous characters (columns 1–20) are followed by the 20 discrete characters (columns 21–40). It can be analysed directly in MrBayes as a mixed data set (Figure 1).


**Figure 1.** An outcome of the simulation of Case 6. (a) the true tree (rooted); (b) the simulated data in NEXUS format containing both continuous and discrete character; (c) the estimated tree (unrooted) using MrBayes.



## Discussion

