# The Canonical (NVT) Ensemble and its Partition Function

**A from-scratch derivation**

*Contents*

1. [What an ensemble is, and why we need NVT](#1)
2. [Deriving the Boltzmann distribution and $Q_{NVT}$ — Method 1 (counting)](#2)
3. [Connecting $Q$ to thermodynamics](#3)
4. [The classical form of $Q_{NVT}$](#4)
5. [Independent particles: distinguishable vs indistinguishable](#5)
6. [Summary, validity limits, and practice problems](#6)

---

<a name="1"></a>

# 1. What an ensemble is, and why we need NVT

## 1.1 Microstate and macrostate

**Macrostate** — the description of a system using a few bulk variables you can control or measure in the lab: number of particles $N$, volume $V$, temperature $T$, energy $E$, pressure $P$. A handful of numbers.

**Microstate** — the complete microscopic description. Quantum mechanically, one quantum state of the whole $N$-particle system. Classically, one point

$$\Gamma = (\mathbf{r}_1,\ldots,\mathbf{r}_N,\ \mathbf{p}_1,\ldots,\mathbf{p}_N)$$

in $6N$-dimensional phase space, where $\mathbf{r}_i$ is the position of particle $i$ and $\mathbf{p}_i = m\mathbf{v}_i$ its momentum.

**One macrostate contains an astronomical number of microstates.** All of statistical mechanics lives in that gap.

## 1.2 The three common ensembles

An **ensemble** is an imaginary collection of a huge number of copies (replicas) of the system, all sharing the same macrostate but each in a different microstate. It is a bookkeeping device invented by Gibbs, not a physical object.

Which variables are held fixed defines which ensemble you have:

| Ensemble | Fixed | Physical picture | Partition function |
|---|---|---|---|
| **Microcanonical** | $N, V, E$ | isolated box — no exchange of anything | $\Omega(N,V,E)$ |
| **Canonical (NVT)** | $N, V, T$ | closed box in a heat bath — energy flows in and out | $Q(N,V,T)$ |
| **Grand canonical** | $\mu, V, T$ | open box — both energy and particles flow | $\Xi(\mu,V,T)$ |

## 1.3 Why NVT is the useful one

A real experiment is almost never done at fixed energy. You put a flask on a bench; the bench is a **heat reservoir** (a thermal bath) that holds the flask at its temperature. Energy flows back and forth freely. What is fixed is **temperature**, not energy.

So in the NVT ensemble:

- $N$ is fixed — no particles enter or leave
- $V$ is fixed — rigid walls
- $T$ is fixed — walls conduct heat, and the system sits in a reservoir so large that exchanging energy with it does not change its temperature
- **$E$ fluctuates** — this is the essential difference from NVE

A single microstate $j$ of the system can therefore have any energy $E_j$. The central question becomes:

> **With what probability $p_j$ does the system occupy microstate $j$?**

Everything below answers that, and the answer contains $Q_{NVT}$.

---

<a name="2"></a>

# 2. Deriving the Boltzmann distribution and $Q_{NVT}$ — Method 1

This is the **counting** (Boltzmann/Gibbs) derivation. It uses only combinatorics and one physical postulate.

## 2.1 The setup

Take $\mathcal{M}$ identical replicas of our NVT system (let $\mathcal{M}$ be enormous — we take $\mathcal{M}\to\infty$ at the end). Place them in thermal contact with one another, then wrap the whole collection in a perfectly insulating wall.

The collection as a whole is therefore **isolated**: its total energy is fixed. But each individual replica is in a heat bath made of all the others — exactly the NVT condition.

Label the possible quantum states of *one* system as $j = 1, 2, 3, \ldots$ with energies $E_1, E_2, E_3, \ldots$ Note: $j$ labels states of the **entire $N$-particle system**, not of one particle.

## 2.2 The occupation vector

Let

$$n_j = \text{number of replicas currently in system-state } j$$

The ordered list $\mathbf{n} = (n_1, n_2, n_3, \ldots)$ is the **occupation vector** of the ensemble. It must satisfy two constraints:

**Constraint 1 — all replicas accounted for:**

$$\sum_j n_j = \mathcal{M}$$

**Constraint 2 — total energy fixed** (the collection is isolated):

$$\sum_j n_j E_j = E_{\text{tot}} = \mathcal{M}\langle E\rangle$$

where $\langle E\rangle$ is the average energy per replica.

## 2.3 How many ways can a given occupation vector be realised?

The replicas are physically distinct objects (replica #1, replica #2, …), so the number of ways to arrange them consistent with a given $\mathbf{n}$ is the standard multinomial count:

$$\Omega(\mathbf{n}) = \frac{\mathcal{M}!}{\prod_j n_j!} = \frac{\mathcal{M}!}{n_1!\,n_2!\,n_3!\cdots}$$

**Why:** there are $\mathcal{M}!$ orderings of the replicas; but reshuffling replicas that sit in the *same* state $j$ produces nothing new, and there are $n_j!$ such reshuffles for state $j$. Divide them out.

## 2.4 The postulate, and the maximisation

**Postulate of equal a priori probabilities:** for an isolated system, every accessible microstate is equally likely. (This is what the ergodic hypothesis justifies dynamically.)

Every arrangement of replicas is therefore equally likely, so the probability of an occupation vector is proportional to $\Omega(\mathbf{n})$. For large $\mathcal{M}$, $\Omega$ is so sharply peaked that the **single most probable** $\mathbf{n}$ represents the ensemble completely.

So: **maximise $\Omega$ subject to the two constraints.**

It is easier to maximise $\ln \Omega$ (same maximum, since $\ln$ is monotonic). Use **Stirling's approximation**, valid for large $n$:

$$\ln n! \approx n\ln n - n$$

Then

$$\ln \Omega = \ln \mathcal{M}! - \sum_j \ln n_j! \approx \left(\mathcal{M}\ln\mathcal{M} - \mathcal{M}\right) - \sum_j\left(n_j\ln n_j - n_j\right)$$

Using $\sum_j n_j = \mathcal{M}$, the two lone terms cancel:

$$\boxed{\ln \Omega = \mathcal{M}\ln\mathcal{M} - \sum_j n_j\ln n_j}$$

## 2.5 Lagrange multipliers

We must maximise $\ln \Omega$ while respecting two constraints. The method of **Lagrange multipliers** handles this: introduce one unknown multiplier per constraint — call them $\alpha$ and $\beta$ — and maximise the unconstrained function

$$\mathcal{L} = \ln \Omega - \alpha\left(\sum_j n_j - \mathcal{M}\right) - \beta\left(\sum_j n_j E_j - E_{\text{tot}}\right)$$

Differentiate with respect to one particular $n_k$ and set to zero. Note $\dfrac{\partial}{\partial n_k}\left(n_k \ln n_k\right) = \ln n_k + 1$:

$$\frac{\partial \mathcal{L}}{\partial n_k} = -\ln n_k - 1 - \alpha - \beta E_k = 0$$

Solve:

$$\ln n_k = -1 - \alpha - \beta E_k \qquad\Longrightarrow\qquad n_k = e^{-1-\alpha}\,e^{-\beta E_k}$$

## 2.6 Eliminate $\alpha$ by normalisation

Apply Constraint 1:

$$\mathcal{M} = \sum_j n_j = e^{-1-\alpha}\sum_j e^{-\beta E_j} \qquad\Longrightarrow\qquad e^{-1-\alpha} = \frac{\mathcal{M}}{\sum_j e^{-\beta E_j}}$$

The probability that a replica is in state $k$ is $p_k = n_k/\mathcal{M}$:

$$\boxed{\;p_k = \frac{e^{-\beta E_k}}{\displaystyle\sum_j e^{-\beta E_j}}\;}$$

This is the **Boltzmann distribution**. The denominator is given its own name — the **canonical partition function**:

$$\boxed{\;Q_{NVT} = \sum_j e^{-\beta E_j}\;}$$

so that

$$p_k = \frac{e^{-\beta E_k}}{Q_{NVT}}$$

The sum runs over **every quantum state of the whole $N$-particle system**. Two states with the same energy are counted twice — that is degeneracy, and it is handled automatically. (If you prefer to sum over energy *levels* rather than states, write $Q = \sum_i g_i e^{-\beta E_i}$ with $g_i$ the degeneracy of level $i$.)

$Q$ is dimensionless, because $\beta E$ is a pure number.

## 2.7 What is $\beta$? — identifying it with temperature

$\beta$ entered as a bare Lagrange multiplier. Its physical meaning must be extracted. We do this by computing the entropy.

**Entropy of the ensemble.** By Boltzmann's relation, $S_{\text{ens}} = k_B \ln \Omega_{\max}$, and the entropy per replica is $S = S_{\text{ens}}/\mathcal{M}$.

Substitute $n_j = \mathcal{M}p_j$ into the boxed $\ln \Omega$ from §2.4:

$$\sum_j n_j \ln n_j = \sum_j \mathcal{M}p_j\left(\ln\mathcal{M} + \ln p_j\right) = \mathcal{M}\ln\mathcal{M} + \mathcal{M}\sum_j p_j\ln p_j$$

so

$$\ln \Omega = \mathcal{M}\ln\mathcal{M} - \mathcal{M}\ln\mathcal{M} - \mathcal{M}\sum_j p_j\ln p_j = -\mathcal{M}\sum_j p_j\ln p_j$$

Therefore

$$\boxed{\;S = -k_B\sum_j p_j\ln p_j\;}$$

the **Gibbs entropy formula** — derived, not assumed.

**Now substitute the Boltzmann distribution.** Since $\ln p_j = -\beta E_j - \ln Q$:

$$S = -k_B\sum_j p_j\left(-\beta E_j - \ln Q\right) = k_B\beta\sum_j p_jE_j + k_B\ln Q\sum_j p_j$$

With $\sum_j p_j = 1$ and $\sum_j p_jE_j = \langle E\rangle$:

$$\boxed{\;S = k_B\beta\langle E\rangle + k_B\ln Q\;}$$

**Compare with thermodynamics.** The thermodynamic definition of temperature is

$$\left(\frac{\partial S}{\partial E}\right)_{N,V} = \frac{1}{T}$$

Differentiate our expression for $S$ with respect to $\langle E\rangle$. Both $\beta$ and $Q$ depend on $\langle E\rangle$ (through $\beta$), so use the chain rule:

$$\frac{\partial S}{\partial\langle E\rangle} = k_B\beta + k_B\langle E\rangle\frac{d\beta}{d\langle E\rangle} + k_B\frac{\partial \ln Q}{\partial\beta}\frac{d\beta}{d\langle E\rangle}$$

We will show in §3.1 that $\dfrac{\partial\ln Q}{\partial\beta} = -\langle E\rangle$. The last two terms then cancel exactly, leaving

$$\frac{\partial S}{\partial\langle E\rangle} = k_B\beta = \frac{1}{T}$$

$$\boxed{\;\beta = \frac{1}{k_BT}\;}$$

with $k_B = 1.381\times10^{-23}$ J/K the Boltzmann constant. **Temperature enters statistical mechanics as a Lagrange multiplier enforcing energy conservation** — nothing more mysterious than that.

---

<a name="3"></a>

# 3. Connecting $Q$ to thermodynamics

Once you have $Q$, every thermodynamic quantity follows by differentiation. These are the reasons $Q$ matters.

## 3.1 Average energy

$$\langle E\rangle = \sum_j p_jE_j = \frac{1}{Q}\sum_j E_je^{-\beta E_j}$$

Notice that $\dfrac{\partial}{\partial\beta}e^{-\beta E_j} = -E_je^{-\beta E_j}$. So

$$\frac{\partial Q}{\partial\beta} = -\sum_j E_je^{-\beta E_j} = -Q\langle E\rangle$$

$$\boxed{\;\langle E\rangle = -\frac{\partial\ln Q}{\partial\beta} = k_BT^2\frac{\partial\ln Q}{\partial T}\;}$$

(This is the identity promised in §2.7.)

## 3.2 Helmholtz free energy — the master relation

Rearrange the boxed entropy expression of §2.7 using $\beta = 1/k_BT$:

$$S = \frac{\langle E\rangle}{T} + k_B\ln Q \qquad\Longrightarrow\qquad \langle E\rangle - TS = -k_BT\ln Q$$

The left side is the Helmholtz free energy $F = E - TS$. Hence

$$\boxed{\;F = -k_BT\ln Q_{NVT}\;}$$

**This is the single most important equation in the canonical ensemble.** $F$ is the natural thermodynamic potential at fixed $N,V,T$, and everything else comes from its derivatives:

$$S = -\left(\frac{\partial F}{\partial T}\right)_{N,V},\qquad P = -\left(\frac{\partial F}{\partial V}\right)_{N,T},\qquad \mu = \left(\frac{\partial F}{\partial N}\right)_{V,T}$$

## 3.3 Energy fluctuations and heat capacity

Differentiating $\langle E\rangle$ once more gives the variance:

$$\langle E^2\rangle - \langle E\rangle^2 = -\frac{\partial\langle E\rangle}{\partial\beta} = k_BT^2C_V$$

Two lessons. First, **fluctuations are related to a response function** — an example of the fluctuation–dissipation theorem. Second, since $\langle E\rangle \propto N$ and the variance $\propto N$, the *relative* fluctuation scales as

$$\frac{\sigma_E}{\langle E\rangle} \sim \frac{1}{\sqrt N}$$

For $N \sim 10^{23}$ this is $\sim 10^{-12}$ — utterly unmeasurable. **That is why NVE and NVT give identical thermodynamics in the thermodynamic limit**, even though one fixes energy and the other lets it fluctuate.

---

<a name="4"></a>

# 4. The classical form of $Q_{NVT}$

## 4.1 The problem with the exact formula

$Q = \sum_j e^{-\beta E_j}$ is exact but unusable: it requires the full energy spectrum of $10^{23}$ interacting particles. We now convert it into something computable.

## 4.2 Sum over states → integral over phase space

Classically, a microstate is a point $\Gamma$ in $6N$-dimensional phase space and the energy is the Hamiltonian $H(\Gamma)$. States form a continuum, so

$$\sum_j e^{-\beta E_j} \;\longrightarrow\; C\int e^{-\beta H(\Gamma)}\,d\Gamma$$

$Q$ must be dimensionless, so the constant $C$ must have units of 1/(position × momentum)$^{3N}$. Finding $C$ is the work of the next two subsections.

**Validity:** this replacement assumes energy levels are spaced far more finely than $k_BT$. For translational motion of atoms in a macroscopic box the spacing is $\sim 10^{-9}\,k_BT$, so it is superb. For molecular vibrations it is *not* valid (see §6.2).

## 4.3 Where $h^{3N}$ comes from

**Claim: one quantum state occupies phase-space volume $h$ per degree of freedom**, where $h = 6.626\times10^{-34}$ J·s is Planck's constant.

*Proof from the 1-D box.* A particle confined to a line of length $L$ has standing-wave states with $\lambda = 2L/n$, so by the de Broglie relation $p = h/\lambda$:

$$p_n = \frac{nh}{2L},\qquad n = 1,2,3,\ldots$$

Consecutive states are spaced by $\Delta p = h/2L$, so the number of states in a momentum window $dp$ is

$$\frac{dp}{\Delta p} = \frac{2L\,dp}{h}$$

The corresponding phase-space area is (length $L$) × (momentum range $2\,dp$, since momentum can point either way) $= 2L\,dp$. Dividing:

$$\frac{\text{phase-space area}}{\text{number of states}} = \frac{2L\,dp}{2L\,dp/h} = h \qquad\checkmark$$

This is the uncertainty principle expressed as bookkeeping: it is meaningless to count states inside a cell of area smaller than $h$. With $3N$ degrees of freedom, the volume per state is $h^{3N}$, so $C \propto 1/h^{3N}$.

## 4.4 Where $N!$ comes from

Identical particles are **indistinguishable**: exchanging particle 1 and particle 2 does not create a new physical state. The phase-space integral does not know this. It ranges over $\mathbf{r}_1$ and $\mathbf{r}_2$ independently, so it visits

- "particle 1 at A, particle 2 at B", and
- "particle 1 at B, particle 2 at A"

as two separate points, though physically they are one state. There are $N!$ permutations of $N$ labels, so we divide by $N!$:

$$Q_{NVT} = \frac{1}{N!\,h^{3N}}\int e^{-\beta H(\Gamma)}\,d\Gamma$$

Two remarks:

- **Without $N!$, entropy is not extensive** — doubling the system would not double $S$. That inconsistency is the **Gibbs paradox**, and this factor is its resolution.
- **$N!$ is an approximation.** It assumes every configuration has exactly $N!$ distinct permutations, which requires that no two particles occupy the same state. Valid when accessible states vastly outnumber particles (§5.4).

## 4.5 Splitting the Hamiltonian

$$H(\Gamma) = \underbrace{\sum_{i=1}^{N}\frac{\mathbf{p}_i^{\,2}}{2m}}_{\text{kinetic — momenta only}} \;+\; \underbrace{U(\mathbf{r}_1,\ldots,\mathbf{r}_N)}_{\text{potential — positions only}}$$

Here $\mathbf{p}_i^{\,2} = p_{ix}^2+p_{iy}^2+p_{iz}^2$, and $U$ is the full interaction energy (pair potentials, many-body terms, whatever your force field provides).

Since $e^{A+B}=e^Ae^B$, and since the first factor contains no positions while the second contains no momenta, the $6N$-dimensional integral **factorises**:

$$Q_{NVT} = \frac{1}{N!h^{3N}}\left[\int e^{-\beta\sum_i\mathbf{p}_i^2/2m}\,d^{3N}p\right]\left[\int e^{-\beta U}\,d^{3N}r\right]$$

*(This split requires forces to depend only on positions — true for essentially all molecular systems, false in a magnetic field.)*

## 4.6 The momentum integral — always solvable

The exponent is a sum of $3N$ independent squared terms, so the integral is a product of $3N$ identical one-dimensional Gaussians:

$$\int e^{-\beta\sum\mathbf{p}^2/2m}d^{3N}p = \left[\int_{-\infty}^{\infty}e^{-\beta p^2/2m}\,dp\right]^{3N}$$

**The Gaussian integral.** We need $J = \int_{-\infty}^{\infty}e^{-ax^2}dx$. Square it and switch to polar coordinates ($x = r\cos\theta$, $y = r\sin\theta$, $dx\,dy = r\,dr\,d\theta$):

$$J^2 = \int_{-\infty}^{\infty}\!\!\int_{-\infty}^{\infty}e^{-a(x^2+y^2)}dx\,dy = \int_0^{2\pi}\!\!\int_0^{\infty}e^{-ar^2}r\,dr\,d\theta = 2\pi\cdot\frac{1}{2a} = \frac{\pi}{a}$$

$$\boxed{\;\int_{-\infty}^{\infty}e^{-ax^2}dx = \sqrt{\frac{\pi}{a}}\;}$$

With $a = \beta/2m$:

$$\int_{-\infty}^{\infty}e^{-\beta p^2/2m}dp = \sqrt{\frac{2\pi m}{\beta}} = \sqrt{2\pi mk_BT}$$

(Limits are $-\infty$ to $+\infty$ because momentum is unbounded and signed.) Hence

$$\int e^{-\beta\sum\mathbf{p}^2/2m}\,d^{3N}p = \left(2\pi mk_BT\right)^{3N/2}$$

## 4.7 The thermal de Broglie wavelength appears

Combine with $h^{3N}$:

$$\frac{(2\pi mk_BT)^{3N/2}}{h^{3N}} = \left[\frac{\sqrt{2\pi mk_BT}}{h}\right]^{3N} = \frac{1}{\Lambda^{3N}}$$

where

$$\boxed{\;\Lambda \equiv \frac{h}{\sqrt{2\pi mk_BT}}\;}$$

is the **thermal de Broglie wavelength** — the effective quantum "size" of the particle at temperature $T$. It has units of length (check: J·s / √(kg·J) = m ✓).

**Key observation: the momentum integral was done exactly, with no reference to $U$.** Interactions, phases, crystals — none of it touches this factor. $\Lambda$ is universal; $V/\Lambda^3$ is not.

## 4.8 The result

$$\boxed{\;Q_{NVT} = \frac{1}{N!\,\Lambda^{3N}}\int e^{-\beta U(\mathbf{r}_1,\ldots,\mathbf{r}_N)}\,d\mathbf{r}_1\cdots d\mathbf{r}_N\;}$$

The remaining integral is the **configurational integral**:

$$Z_{NVT} \equiv \int e^{-\beta U}\,d\mathbf{r}_1\cdots d\mathbf{r}_N \qquad\Longrightarrow\qquad Q_{NVT} = \frac{Z_{NVT}}{N!\Lambda^{3N}}$$

$Z$ contains all the physics of interacting matter and has **no analytic solution for any realistic potential**. Monte Carlo and molecular dynamics exist to sample it.

**Dimensional check:** $Z$ has units m$^{3N}$; $\Lambda^{-3N}$ has m$^{-3N}$; product dimensionless ✓

## 4.9 Ideal gas check

Set $U = 0$. Each position integral gives $V$:

$$Z = V^N \qquad\Longrightarrow\qquad Q_{NVT}^{\text{ideal}} = \frac{V^N}{N!\Lambda^{3N}} = \frac{1}{N!}\left(\frac{V}{\Lambda^3}\right)^N$$

Recovering $q = V/\Lambda^3$ for a single particle — the same result the quantum route gives by summing over particle-in-a-box levels.

**Does it give real thermodynamics?**

$$F = -k_BT\ln Q = -k_BT\left[N\ln V - 3N\ln\Lambda - \ln N!\right]$$

Only $N\ln V$ depends on $V$, so

$$P = -\left(\frac{\partial F}{\partial V}\right)_{T,N} = k_BT\frac{N}{V} \qquad\Longrightarrow\qquad PV = Nk_BT \quad\checkmark$$

The ideal gas law, derived rather than assumed.

## 4.10 Mixtures

With more than one species, each gets its own $\Lambda$ (different masses) and its own permutation factor:

$$Q_{NVT} = \frac{Z_{NVT}}{\prod_s N_s!\,\Lambda_s^{3N_s}}$$

For CrCl$_3$ treated atomistically, Cr and Cl have separate $\Lambda$ values.

---

<a name="5"></a>

# 5. Independent particles: distinguishable vs indistinguishable

Now the question you asked about specifically. Everything in this section assumes **non-interacting (independent) particles**, i.e. $U = 0$ between particles, so total energy is a plain sum of single-particle energies.

## 5.1 The single-particle partition function

For one particle with allowed energies $\varepsilon_1, \varepsilon_2, \varepsilon_3,\ldots$ define

$$q = \sum_i e^{-\beta\varepsilon_i}$$

**Notation discipline (this trips everyone up):**

- **lowercase $q$** — one particle, sum over *single-particle* states
- **uppercase $Q$** — the whole $N$-particle system, sum over *system* states

## 5.2 Distinguishable particles: $Q = q^N$

"Distinguishable" means each particle carries a permanent label that physically identifies it — most commonly because it is **localised** at a fixed position: atoms on lattice sites in a crystal, spins fixed in a solid, adsorbates on specific surface sites. Site A's atom and site B's atom are different objects because they are at different places.

A system state is then specified by naming which single-particle state *each labelled particle* occupies: $(i_1, i_2, \ldots, i_N)$, where particle 1 is in state $i_1$, etc. The total energy is

$$E = \varepsilon_{i_1} + \varepsilon_{i_2} + \cdots + \varepsilon_{i_N}$$

So

$$Q = \sum_{i_1}\sum_{i_2}\cdots\sum_{i_N}e^{-\beta(\varepsilon_{i_1}+\cdots+\varepsilon_{i_N})} = \sum_{i_1}e^{-\beta\varepsilon_{i_1}}\sum_{i_2}e^{-\beta\varepsilon_{i_2}}\cdots\sum_{i_N}e^{-\beta\varepsilon_{i_N}}$$

Every factor is the same sum, so

$$\boxed{\;Q_{\text{dist}} = q^N\;}$$

**No $N!$.** Swapping the state of the atom on site A with that of the atom on site B genuinely produces a different physical configuration — the sites are distinguishable.

*This is the correct formula for the Einstein crystal, for localised adsorbates, and for any lattice model.*

## 5.3 Indistinguishable particles: $Q = q^N/N!$

For a **gas**, particles are delocalised and genuinely identical — there is no label. "Atom 1 in state $i$, atom 2 in state $j$" and "atom 1 in state $j$, atom 2 in state $i$" are the **same physical state**, counted twice by $q^N$.

If all $N$ particles occupy *different* single-particle states, exactly $N!$ terms in the expansion of $q^N$ correspond to one physical state. Divide:

$$\boxed{\;Q_{\text{indist}} \approx \frac{q^N}{N!}\;}$$

**But this is only approximate**, because terms in which two or more particles share a single-particle state have *fewer* than $N!$ permutations, so they get over-divided. The next subsection shows exactly how this fails, and when it doesn't matter.

## 5.4 Worked example — where $q^N/N!$ breaks

Take $N = 2$ particles and just **2 single-particle states**, with energies $0$ and $\varepsilon$. Write $x \equiv e^{-\beta\varepsilon}$, so $q = 1 + x$.

**(a) Distinguishable.** List all assignments (particle A's state, particle B's state):

| A | B | Energy | Boltzmann factor |
|---|---|---|---|
| 0 | 0 | 0 | 1 |
| 0 | $\varepsilon$ | $\varepsilon$ | $x$ |
| $\varepsilon$ | 0 | $\varepsilon$ | $x$ |
| $\varepsilon$ | $\varepsilon$ | $2\varepsilon$ | $x^2$ |

$$Q_{\text{dist}} = 1 + 2x + x^2 = (1+x)^2 = q^2 \quad\checkmark$$

**(b) Identical bosons** (indistinguishable, any number per state). Now only the *occupation numbers* matter:

| Occupation | Energy | Factor |
|---|---|---|
| both in state 0 | 0 | 1 |
| one in each | $\varepsilon$ | $x$ |
| both in state $\varepsilon$ | $2\varepsilon$ | $x^2$ |

$$Q_{\text{BE}} = 1 + x + x^2$$

**(c) Identical fermions** (Pauli exclusion — at most one per state). Only one arrangement survives:

$$Q_{\text{FD}} = x$$

**(d) The approximation.**

$$\frac{q^2}{2!} = \frac{1+2x+x^2}{2} = \tfrac12 + x + \tfrac12 x^2$$

Compare term by term with the boson result:

| Term | Exact (BE) | $q^2/2!$ | Verdict |
|---|---|---|---|
| both in state 0 | $1$ | $\tfrac12$ | **wrong by 2×** |
| one in each | $x$ | $x$ | correct ✓ |
| both in state $\varepsilon$ | $x^2$ | $\tfrac12x^2$ | **wrong by 2×** |

**The diagnosis:** the "one in each" term is correct because it really does have $2!$ permutations. The double-occupancy terms have only *one* arrangement, yet were divided by 2 anyway.

## 5.5 When is $q^N/N!$ good enough?

The error lives entirely in terms with multiply-occupied states. Those become negligible when the number of accessible single-particle states vastly exceeds the number of particles:

$$\boxed{\;q \gg N\;}$$

Rough estimate: throwing $N$ particles into $q$ states gives about $N^2/2q$ coincident pairs. That absolute count can be huge, so it is *not* the right measure of error. What matters is the **fraction of particles** caught in a coincidence, which is $\sim N/q$ — and since $\ln Q \propto N$ is extensive, the relative error in $\ln Q$ (hence in $F$, $S$, $P$) is $\sim N/2q$. So the condition to satisfy is $N/q \ll 1$. (For argon at 300 K in 1 cm$^3$: $N^2/2q \approx 1.5\times10^{12}$ coincidences, but only $10^{-7}$ of the particles, giving a relative error $\sim 5\times10^{-8}$ — consistent with the exact ideal-Bose-gas fugacity expansion, whose leading correction is $z/2^{5/2}$ with $z \approx N/q$.)

Equivalently, since $q = V/\Lambda^3$ for translation, the condition reads

$$\frac{V}{\Lambda^3} \gg N \qquad\Longleftrightarrow\qquad \Lambda \ll \left(\frac{V}{N}\right)^{1/3} = \text{mean interparticle spacing}$$

**The quantum sizes of the particles must not overlap.** This is called the **classical**, **dilute**, or **Maxwell–Boltzmann** limit.

*Numbers for argon at 300 K in 1 cm³:* $\Lambda = 1.6\times10^{-11}$ m, so $q = V/\Lambda^3 \approx 2.4\times10^{26}$ against $N \approx 2.7\times10^{19}$ molecules. Then $q/N \approx 10^7 \gg 1$ ✓ — comfortably classical.

*When it fails:* liquid helium below 4 K ($\Lambda \approx 4.4$ Å, comparable to the spacing) → Bose–Einstein condensation and superfluidity. Electrons in a metal ($\Lambda \approx 4$ nm $\gg$ lattice spacing) → Fermi–Dirac statistics, degenerate electron gas.

## 5.6 Summary table

| Case | Physical example | $Q$ | Why |
|---|---|---|---|
| **Distinguishable (localised)** | Einstein crystal, spins on a lattice, site-bound adsorbates | $q^N$ | position labels the particle; permutations are real, distinct states |
| **Indistinguishable, dilute** ($q\gg N$) | ordinary gas at ordinary $T$ | $q^N/N!$ | permutations give the same state; multiple occupancy negligible |
| **Indistinguishable, dense/cold — bosons** | liquid He-4, photons | $\prod_i \dfrac{1}{1-e^{-\beta\varepsilon_i}}$ | occupation numbers are the state; any $n_i \ge 0$ |
| **Indistinguishable, dense/cold — fermions** | electrons in a metal | $\prod_i \left(1+e^{-\beta\varepsilon_i}\right)$ | occupation numbers are the state; $n_i \in \{0,1\}$ |

*(The boson and fermion forms are most naturally derived in the grand canonical ensemble, where occupation numbers are unconstrained — a topic for later.)*

## 5.7 The Gibbs paradox, concretely

Why does $N!$ matter so much? Take the ideal gas and compute $F = -k_BT\ln Q$ both ways, using Stirling $\ln N!\approx N\ln N - N$.

**Without $N!$:**

$$F = -Nk_BT\ln\left(\frac{V}{\Lambda^3}\right)$$

Double the system ($N\to 2N$, $V\to 2V$ at the same $T$): $F \to -2Nk_BT\ln(2V/\Lambda^3) \neq 2F$. **Not extensive — wrong.** Entropy would increase on mixing two identical gases, which is absurd.

**With $N!$:**

$$F = -k_BT\left[N\ln\frac{V}{\Lambda^3} - N\ln N + N\right] = -Nk_BT\left[\ln\frac{V}{N\Lambda^3} + 1\right]$$

Now $F$ depends on $N$ and on the *intensive* density $V/N$, so doubling both doubles $F$. **Extensive ✓** — and mixing identical gases produces no entropy change, as it must.

---

<a name="6"></a>

# 6. Summary, validity limits, and practice problems

## 6.1 The chain of results

$$\text{count arrangements} \;\to\; p_j = \frac{e^{-\beta E_j}}{Q} \;\to\; Q = \sum_j e^{-\beta E_j} \;\to\; F = -k_BT\ln Q \;\to\; \text{all thermodynamics}$$

**Master formulas**

| Quantity | Formula |
|---|---|
| Boltzmann probability | $p_j = e^{-\beta E_j}/Q$ |
| Partition function (exact) | $Q = \sum_j e^{-\beta E_j}$, $\beta = 1/k_BT$ |
| Partition function (classical) | $Q = \dfrac{1}{N!\Lambda^{3N}}\displaystyle\int e^{-\beta U}d\mathbf{r}^N$ |
| Thermal wavelength | $\Lambda = h/\sqrt{2\pi mk_BT}$ |
| Free energy | $F = -k_BT\ln Q$ |
| Average energy | $\langle E\rangle = -\partial\ln Q/\partial\beta$ |
| Entropy | $S = -k_B\sum_j p_j\ln p_j$ |
| Independent + distinguishable | $Q = q^N$ |
| Independent + indistinguishable (dilute) | $Q = q^N/N!$ |
| Ideal monatomic gas | $Q = \dfrac{1}{N!}\left(\dfrac{V}{\Lambda^3}\right)^N$ |

## 6.2 Quantum sum vs classical integral — when they differ

They are the **same quantity**, one exact, one its classical limit. The criterion is always: level spacing vs $k_BT$.

| Degree of freedom | Typical spacing / $k_BT$ at 300 K | Classical form OK? |
|---|---|---|
| Translation (macroscopic box) | $\sim 10^{-9}$ | yes, excellently |
| Rotation (small molecule) | $\sim 10^{-2}$ | usually yes |
| Vibration ($\sim 400$ cm$^{-1}$) | $\sim 2$ | **no** — must sum quantum states |
| Electronic | $\gg 1$ | **no** — usually only ground state matters |

*Example.* For a mode at 400 cm$^{-1}$ ($\hbar\omega = 7.95\times10^{-21}$ J), write $x = \beta\hbar\omega$:

| $T$ | $x$ | Quantum $q = \dfrac{1}{1-e^{-x}}$ | Classical $q = 1/x$ | Error |
|---|---|---|---|---|
| 300 K | 1.92 | 1.17 | 0.52 | 125% |
| 900 K | 0.64 | 2.12 | 1.56 | 26% |
| 5000 K | 0.115 | 9.18 | 8.70 | 5% |

A classical $q$ below 1 is a red flag: $q$ counts accessible states and can never fall below 1.

**Practice:** treat translation (and usually rotation) classically; sum vibrational and electronic states quantum-mechanically. This is exactly what standard thermochemistry codes do.

## 6.3 All assumptions, stated honestly

1. **Equal a priori probabilities** for the isolated ensemble (justified by the ergodic hypothesis).
2. **Large $\mathcal{M}$**, so that the most probable occupation vector dominates (Stirling's approximation).
3. **Classical limit**: level spacing $\ll k_BT$, equivalently $\Lambda \ll$ interparticle spacing.
4. **$h^{3N}$** phase-space cell — imported from quantum mechanics; not derivable classically.
5. **$N!$** indistinguishability — valid only when $q \gg N$.
6. **$H = $ kinetic + position-only potential** — fails for velocity-dependent forces (magnetic fields).
7. **Single species of mass $m$** — mixtures need $\prod_s N_s!\Lambda_s^{3N_s}$.

## 6.4 Why this matters for simulation

The factorisation of §4.5 has a direct practical consequence:

- **Monte Carlo** never computes momenta. The factor $\Lambda^{-3N}$ is a known constant that cancels from every average of a position-dependent property, so MC samples $e^{-\beta U}$ over configurations alone. This is why MC has no time and no velocities yet yields correct thermodynamics.
- **Molecular dynamics** carries momenta, but their distribution is the analytically known Maxwell–Boltzmann result implied by the same Gaussian. They exist to generate dynamics, not new thermodynamic information.
- Both converge to identical averages — the ergodic hypothesis, now visible in the structure of $Q$ itself.
- **$Z_{NVT}$ is the hard part, and it is the only hard part.** Every free-energy method (umbrella sampling, metadynamics, thermodynamic integration) is a scheme for sampling it where direct simulation cannot.

---

## 6.5 Practice problems

### Conceptual

**C1.** $\beta$ appeared as a Lagrange multiplier with no physical meaning attached. Trace the argument that identifies it with $1/k_BT$, and state which thermodynamic definition of temperature was used.

**C2.** Why does the derivation of $Q = q^N$ require no $N!$, while $Q = q^N/N!$ does? Answer in terms of what physically changes when two particles are swapped.

**C3.** In §5.4, the $q^2/2!$ approximation got the "one in each state" term exactly right but the double-occupancy terms wrong by a factor of 2. Explain why, and state the condition under which this error becomes irrelevant.

**C4.** The momentum integral in §4.6 was evaluated exactly, without any reference to $U$. Explain why interactions cannot affect it, and name the one physical situation where this would break down.

**C5.** Atoms in a crystal are identical, yet we use $Q = q^N$ with no $N!$. Is this a contradiction? Explain.

### Numerical

**N1.** Verify the fluctuation result. For a monatomic ideal gas, $\langle E\rangle = \tfrac32Nk_BT$.

(a) Compute $C_V = \partial\langle E\rangle/\partial T$.
(b) Use $\sigma_E^2 = k_BT^2C_V$ to get $\sigma_E$.
(c) Form $\sigma_E/\langle E\rangle$ and evaluate it for $N = 10^{23}$. Comment on why NVE and NVT agree.

**N2.** Two-level system, one particle, energies $0$ and $\varepsilon$.

(a) Write $q$ exactly.
(b) Evaluate $q$ at $k_BT = 0.1\varepsilon$, $\varepsilon$, and $10\varepsilon$.
(c) Give the limits as $T\to0$ and $T\to\infty$, and interpret each in terms of accessible states.
(d) Compute $\langle E\rangle$ using $\langle E\rangle = -\partial\ln q/\partial\beta$ and check the two limits.

**N3.** Three distinguishable particles on the ladder $\varepsilon_i = 0,\varepsilon,2\varepsilon,3\varepsilon,\ldots$ with total energy $3\varepsilon$.

(a) List all allowed occupation vectors (check both $\sum n_i = N$ and $\sum n_i\varepsilon_i = E$).
(b) Compute $\Omega = N!/\prod n_i!$ for each.
(c) Find $\Omega_{\text{total}}$ and the probability of each distribution.
(d) Which is most probable, and what is the physical pattern?

**N4.** Thermal wavelength for a chromium atom ($m = 52.0$ u, $1$ u $= 1.661\times10^{-27}$ kg) at $T = 900$ K.

(a) Compute $\Lambda$ in m and in Å.
(b) The Cr–Cl bond length is about 2.3 Å. Is a classical treatment justified?
(c) Recompute at $T = 10$ K. By what factor does $\Lambda$ grow, and why that factor?

**N5.** Derive the Sackur–Tetrode entropy. Start from $Q = V^N/(N!\Lambda^{3N})$, use $F = -k_BT\ln Q$, Stirling's approximation, and $S = -(\partial F/\partial T)_{N,V}$. Remember $\Lambda\propto T^{-1/2}$, so $\ln\Lambda = \text{const} - \tfrac12\ln T$. Confirm you obtain

$$S = Nk_B\left[\ln\frac{V}{N\Lambda^3} + \frac{5}{2}\right]$$

**N6.** Check the classical limit of a vibration. For a mode at $\tilde\nu = 250$ cm$^{-1}$ ($1$ cm$^{-1} = 1.986\times10^{-23}$ J):

(a) Find the temperature at which $x = \hbar\omega/k_BT = 0.1$.
(b) At that temperature compute quantum $q = 1/(1-e^{-x})$ and classical $q = 1/x$; give the percentage error.
(c) Does this support the rule of thumb that classical treatment is acceptable for $x < 0.1$?

---

## Constants

| Symbol | Name | Value |
|---|---|---|
| $k_B$ | Boltzmann constant | $1.381\times10^{-23}$ J/K $= 8.617\times10^{-5}$ eV/K |
| $h$ | Planck constant | $6.626\times10^{-34}$ J·s |
| $\hbar$ | reduced Planck constant | $1.055\times10^{-34}$ J·s |
| $N_A$ | Avogadro number | $6.022\times10^{23}$ mol$^{-1}$ |
| $R$ | gas constant | $8.314$ J mol$^{-1}$K$^{-1}$ |
| — | atomic mass unit | $1$ u $= 1.661\times10^{-27}$ kg |
| — | $k_BT$ at 300 K | $4.14\times10^{-21}$ J $= 0.02585$ eV |
| — | 1 cm$^{-1}$ in energy | $1.986\times10^{-23}$ J |
