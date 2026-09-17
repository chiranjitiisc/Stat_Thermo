# Pressure from the Partition Function, and Understanding $q$

**Companion notes to *The Canonical (NVT) Ensemble and its Partition Function***

*Contents*

1. [Deriving pressure from $Q_{NVT}$ — and $PV = k_BT$](#1)
2. [What $q$ actually means](#2)
3. [The temperature limits: $T\to 0$ and $T\to\infty$](#3)
4. [Why $q \gg N$ justifies dividing by $N!$ — a physical feel](#4)
5. [Practice problems](#5)

---

<a name="1"></a>

# 1. Deriving pressure from $Q_{NVT}$

## 1.1 Where the pressure formula comes from

Start from the master relation $F = -k_BT\ln Q$ and the thermodynamic definition of pressure:

$$P = -\left(\frac{\partial F}{\partial V}\right)_{N,T} = k_BT\left(\frac{\partial \ln Q}{\partial V}\right)_{N,T} = \frac{k_BT}{Q}\left(\frac{\partial Q}{\partial V}\right)_{N,T}$$

Now differentiate $Q = \sum_j e^{-\beta E_j}$. The key physical point: **the energy levels themselves depend on volume.** Squeeze the box and every level moves. So

$$\frac{\partial Q}{\partial V} = \sum_j \frac{\partial}{\partial V}e^{-\beta E_j} = -\beta\sum_j\left(\frac{\partial E_j}{\partial V}\right)_N e^{-\beta E_j}$$

Substituting, and using $k_BT\,\beta = 1$:

$$\boxed{\;P = -\frac{\displaystyle\sum_j\left(\frac{\partial E_j}{\partial V}\right)_N e^{-\beta E_j}}{Q_{NVT}}\;}\qquad\text{(Eq. 1.39)}$$

## 1.2 Reading it as an ensemble average

Recognise $p_j = e^{-\beta E_j}/Q$ and the formula becomes

$$P = \left\langle -\frac{\partial E_j}{\partial V}\right\rangle$$

**Pressure is the ensemble average of $-\partial E/\partial V$** — the outward mechanical push that each quantum state exerts on the walls, Boltzmann-weighted by how likely that state is.

*Physical picture:* confining a particle raises its energy levels (smaller box, shorter wavelength, higher $E$). Letting the box expand lowers them. The system therefore "wants" to expand, and that tendency **is** pressure. It follows from quantum confinement alone — no collisions needed in the argument.

## 1.3 Compute $\partial E_j/\partial V$ for a particle in a box

The levels are

$$E_{n_x,n_y,n_z} = \frac{h^2}{8mL^2}\left(n_x^2+n_y^2+n_z^2\right)$$

We need volume dependence, so eliminate $L$. Since $V = L^3$:

$$L = V^{1/3} \qquad\Longrightarrow\qquad L^2 = V^{2/3}$$

Writing $n^2 \equiv n_x^2+n_y^2+n_z^2$:

$$E = \frac{h^2 n^2}{8m}\,V^{-2/3}$$

**All the volume dependence sits in the single factor $V^{-2/3}$.** Differentiate, using $\dfrac{d}{dV}V^{-2/3} = -\tfrac23 V^{-5/3}$:

$$\frac{\partial E}{\partial V} = \frac{h^2n^2}{8m}\left(-\frac{2}{3}\right)V^{-5/3} = -\frac{2}{3}\cdot\frac{1}{V}\cdot\underbrace{\frac{h^2n^2}{8m}V^{-2/3}}_{=\,E}$$

$$\boxed{\;-\left(\frac{\partial E_j}{\partial V}\right)_N = \frac{2}{3}\,\frac{E_j}{V}\;}$$

This holds for **every** state $j$ with the same coefficient $\tfrac{2}{3V}$ — which is exactly what makes the rest of the calculation collapse. It follows purely from $E \propto V^{-2/3}$.

## 1.4 The numerator

$$-\sum_j\left(\frac{\partial E_j}{\partial V}\right)_N e^{-\beta E_j} = \frac{2}{3V}\sum_j E_j\,e^{-\beta E_j}$$

The remaining sum is standard. Since $\dfrac{\partial}{\partial\beta}e^{-\beta E_j} = -E_je^{-\beta E_j}$,

$$\sum_j E_je^{-\beta E_j} = -\frac{\partial Q}{\partial\beta}$$

so

$$\text{numerator} = -\frac{2}{3V}\frac{\partial Q}{\partial\beta}$$

## 1.5 Evaluate explicitly

For a single particle (Eq. 1.36):

$$Q = \frac{V}{\Lambda^3} = V\left(\frac{2\pi m}{\beta h^2}\right)^{3/2} = V\left(\frac{2\pi m}{h^2}\right)^{3/2}\beta^{-3/2}$$

Differentiate with respect to $\beta$, using $\dfrac{d}{d\beta}\beta^{-3/2} = -\tfrac32\beta^{-5/2}$:

$$\frac{\partial Q}{\partial\beta} = -\frac{3}{2}\,V\left(\frac{2\pi m}{h^2}\right)^{3/2}\beta^{-5/2}$$

Substitute. Note the two minus signs cancel, $\tfrac23\times\tfrac32 = 1$, and **the $V$ cancels**:

$$\text{numerator} = -\frac{2}{3V}\left[-\frac{3}{2}V\left(\frac{2\pi m}{h^2}\right)^{3/2}\beta^{-5/2}\right] = \left(\frac{2\pi m}{h^2}\right)^{3/2}\beta^{-5/2}$$

Split $\beta^{-5/2} = \beta^{-1}\cdot\beta^{-3/2}$ and fold $\beta^{-3/2}$ back inside the bracket:

$$\boxed{\;-\sum_j\left(\frac{\partial E_j}{\partial V}\right)_N e^{-\beta E_j} = \frac{1}{\beta}\left(\frac{2\pi m}{\beta h^2}\right)^{3/2}\;}\qquad\text{(Eq. 1.40)}$$

Notice it carries **no $V$**. That is the whole trick, and it is why the final answer is so clean.

## 1.6 Divide by $Q$

$$P = \frac{\text{numerator}}{Q} = \frac{\dfrac{1}{\beta}\left(\dfrac{2\pi m}{\beta h^2}\right)^{3/2}}{V\left(\dfrac{2\pi m}{\beta h^2}\right)^{3/2}} = \frac{1}{\beta V}$$

$$\boxed{\;PV = \frac{1}{\beta} = k_BT\;}$$

The ideal gas law for one particle, derived from quantum energy levels and nothing else.

## 1.7 The shortcut — one line

From §1.3, $-\partial E_j/\partial V = \tfrac{2}{3}E_j/V$ holds state by state, so take the ensemble average directly:

$$P = \left\langle-\frac{\partial E}{\partial V}\right\rangle = \frac{2}{3}\frac{\langle E\rangle}{V} \qquad\Longrightarrow\qquad \boxed{PV = \frac{2}{3}\langle E\rangle}$$

With equipartition $\langle E\rangle = \tfrac32k_BT$ for one particle:

$$PV = \frac{2}{3}\cdot\frac{3}{2}k_BT = k_BT \quad\checkmark$$

**$PV = \tfrac23 E$ is more general than the ideal gas law.** It requires only $E \propto V^{-2/3}$, i.e. non-relativistic free particles. So it also holds for an ideal Bose gas, an ideal Fermi gas, and the degenerate electron gas in a metal — systems where $PV = Nk_BT$ fails completely.

For photons $E \propto V^{-1/3}$ instead, giving $PV = \tfrac13E$ — radiation pressure.

## 1.8 Extending to $N$ particles

For $N$ non-interacting indistinguishable particles, $Q = q^N/N!$ with $q = V/\Lambda^3$:

$$\ln Q = N\ln q - \ln N! = N\ln V - 3N\ln\Lambda - \ln N!$$

Only the first term depends on $V$, so

$$P = k_BT\left(\frac{\partial\ln Q}{\partial V}\right)_{N,T} = \frac{Nk_BT}{V} \qquad\Longrightarrow\qquad \boxed{PV = Nk_BT}$$

**Both $N!$ and $\Lambda$ drop out**, since neither depends on $V$. So pressure is identical for distinguishable and indistinguishable particles. Expected: indistinguishability shifts absolute free energies and entropies, never mechanical quantities.

---

<a name="2"></a>

# 2. What $q$ actually means

## 2.1 The definition, stated carefully

$$q = \sum_{i} e^{-\beta\varepsilon_i}$$

- It is a **Boltzmann-weighted sum**, each term $e^{-\beta\varepsilon_i}$.
- The sum runs over states of a **single particle**, energies $\varepsilon_i$ — not over states of the whole system.
- Writing a single-particle $q$ at all requires the particles to be **independent** (no interaction energy). Only then does $E = \varepsilon_{i_1}+\varepsilon_{i_2}+\cdots$, which lets $Q$ factorise into $q^N$ or $q^N/N!$. A liquid or crystal with real interactions has no single-particle $q$.

## 2.2 Three precise points

**(a) The sum is over *all* states, not the "accessible" ones.**

You never pre-select which states are accessible. Sum over every state and let the Boltzmann factor do the selecting:

| Energy | Weight $e^{-\beta\varepsilon_i}$ | Contribution |
|---|---|---|
| $\varepsilon_i \ll k_BT$ | $\approx 1$ | full |
| $\varepsilon_i \sim k_BT$ | between 0 and 1 | partial |
| $\varepsilon_i \gg k_BT$ | $\approx 0$ | none |

"Accessible" is an **output** of the calculation, not an input. That is exactly why $q$ depends on temperature.

**(b) States, not levels — unless you insert degeneracy.**

The sum runs over individual quantum **states**. States sharing an energy are counted separately. From the particle in a box, $(2,1,1)$, $(1,2,1)$, $(1,1,2)$ all have $E = 6\varepsilon_0$ and contribute **three** terms. Equivalently:

$$q = \sum_{\text{states } i} e^{-\beta\varepsilon_i} = \sum_{\text{levels } i} g_i\,e^{-\beta\varepsilon_i}$$

with $g_i$ the degeneracy. Same number — just don't mix the forms.

**(c) $q$ depends on where you put zero of energy.**

Shift every energy by a constant $\varepsilon_0$ and $q \to q\,e^{-\beta\varepsilon_0}$.

**Convention: measure from the ground state**, so $\varepsilon_{\text{ground}} = 0$ and its term is exactly 1. Then every term lies in $(0,1]$ and $q \ge 1$ always — which is what licenses reading $q$ as a count of states. (This is why a classical $q$ below 1, such as the 0.52 obtained for a molecular vibration at 300 K, immediately flags a broken approximation.)

## 2.3 The best one-line description

> **$q$ is the effective number of single-particle states thermally accessible at temperature $T$, each weighted by how reachable it is.**

## 2.4 Numerical feel

Ladder $\varepsilon_i = 0, \varepsilon, 2\varepsilon, 3\varepsilon,\ldots$ At $k_BT = \varepsilon$ (so $\beta\varepsilon = 1$):

| level | $\varepsilon_i$ | $e^{-\beta\varepsilon_i}$ |
|---|---|---|
| 0 | 0 | 1.000 |
| 1 | $\varepsilon$ | 0.368 |
| 2 | $2\varepsilon$ | 0.135 |
| 3 | $3\varepsilon$ | 0.050 |
| 4 | $4\varepsilon$ | 0.018 |

$$q = \frac{1}{1-e^{-1}} = 1.58$$

Read: **about 1.6 states effectively in play** — the ground state plus a little of the first excited. Everything above level 3 is switched off by the exponential.

At $k_BT = 10\varepsilon$: $\;q = 1/(1-e^{-0.1}) = 10.5$ — about ten states in play, matching the rule that levels within $\sim k_BT$ of the ground state participate.

## 2.5 The geometric version

For translation we derived $q = V/\Lambda^3$. That literally reads:

> chop the box into cells of volume $\Lambda^3$ (the quantum size of a particle); $q$ is the number of such cells.

Same statement as §2.3, made geometric.

## 2.6 Temperature is a knob on access, not on existence

> **Temperature does not create states. It grants access to states that were always there.**

| Set by | Determines |
|---|---|
| $V$, mass $m$, the potential / molecular structure | **which states exist** — the ladder $\varepsilon_0,\varepsilon_1,\ldots$ and its spacing |
| $T$ | **how far up that fixed ladder** thermal energy reaches |

So $q \approx$ number of states with $\varepsilon_i \lesssim k_BT$: raise $T$, raise the ceiling, sweep in more rungs.

**Monotonicity, in one line.** Differentiating $q = \sum_i e^{-\varepsilon_i/k_BT}$:

$$\frac{dq}{dT} = \sum_i \frac{\varepsilon_i}{k_BT^2}\,e^{-\varepsilon_i/k_BT} > 0$$

Every term is positive, so **heating always increases $q$**.

## 2.7 Scaling for translation

$$q = \frac{V}{\Lambda^3},\qquad \Lambda \propto T^{-1/2} \qquad\Longrightarrow\qquad \boxed{q \propto V\,T^{3/2}}$$

The two knobs do different jobs:

- $q \propto V$ — a bigger box has more finely spaced levels, so more of them fall under a fixed ceiling. More states *exist* in range.
- $q \propto T^{3/2}$ — a hotter system raises the ceiling itself.

Argon in 1 cm³:

| $T$ | $q$ |
|---|---|
| 300 K | $2.4\times10^{26}$ |
| 600 K | $6.8\times10^{26}$ ($2^{3/2}\times$) |
| 1200 K | $1.9\times10^{27}$ |

---

<a name="3"></a>

# 3. The temperature limits

## 3.1 $T \to 0$: why $q \to 1$ and not $0$

A common stumbling block: "$e^{-\infty} = 0$, so surely the sum of zeros is zero?"

Write the sum out term by term, with the ground state at zero energy ($\varepsilon_0 = 0$):

$$q = e^{-\beta\varepsilon_0} + e^{-\beta\varepsilon_1} + e^{-\beta\varepsilon_2} + \cdots$$

**Look at the first term:**

$$e^{-\beta\varepsilon_0} = e^{-\beta\times 0} = e^{0} = 1$$

**$\beta \times 0 = 0$ no matter how large $\beta$ gets.** The exponent never grows, so this term equals 1 at *every* temperature — at 300 K, at 1 K, at $10^{-9}$ K.

The others do vanish: for $\varepsilon_i > 0$, $\beta\varepsilon_i \to \infty$ so $e^{-\beta\varepsilon_i}\to 0$. Hence

$$q = \underbrace{1}_{\text{ground state}} + \underbrace{0 + 0 + \cdots}_{\text{excited states}} = 1$$

**It is not a sum of zeros — it is 1 plus a sum of zeros.**

Watch it happen, two-level system with $x = \varepsilon/k_BT$:

| $k_BT$ | $x$ | ground term | excited term $e^{-x}$ | $q$ |
|---|---|---|---|---|
| $100\varepsilon$ | 0.01 | **1** | 0.990 | 1.990 |
| $10\varepsilon$ | 0.1 | **1** | 0.905 | 1.905 |
| $\varepsilon$ | 1 | **1** | 0.368 | 1.368 |
| $0.1\varepsilon$ | 10 | **1** | $4.5\times10^{-5}$ | 1.00005 |
| $0.01\varepsilon$ | 100 | **1** | $10^{-44}$ | 1.000… |
| $\to 0$ | $\to\infty$ | **1** | $\to 0$ | $\to 1$ |

The first column never budges; only the second dies.

**Physical reading:** at absolute zero the particle is definitely *somewhere* — in its ground state. One state accessible, so $q = 1$. If $q$ went to zero it would say "no states available at all," i.e. the particle doesn't exist.

**Caveat.** This clean result depends on the convention $\varepsilon_0 = 0$. If the ground state sits at $\varepsilon_0 = 5$ eV instead, then $q = e^{-5\beta}[1 + \cdots] \to 0$ as $T\to 0$. Harmless for thermodynamics (it shifts $F$ by the constant $\varepsilon_0$) but it destroys the counting interpretation. Hence the convention.

**Reading the ratio, not the number.** $k_BT = 0.1\varepsilon$ means thermal energy is one *tenth* of the gap — that is **cold**. $k_BT = 100\varepsilon$ is **hot**. Always compare $k_BT$ against the gap and work with the dimensionless $x = \varepsilon/k_BT$:

- $x \gg 1$ → cold → excited states unreachable → $q \to 1$
- $x \approx 1$ → crossover, partial occupation
- $x \ll 1$ → hot → all states equally likely → $q \to$ number of states

*(Dimensional check that catches most algebra slips: the exponent must be dimensionless. It is $\varepsilon$ **divided by** $k_BT$, never multiplied.)*

## 3.2 $T \to \infty$

The one controlling fact: $\beta = 1/k_BT \to 0$, so **every** Boltzmann factor $\to 1$.

**(a) The weighting stops discriminating.** A state costing 100 eV becomes exactly as likely as the ground state. The system becomes completely indifferent to energy. This is the deepest statement of what temperature is: the parameter controlling *how much energy matters*. At $T=\infty$ it matters not at all.

**(b) $q \to$ total number of states.**

$$q = \sum_i e^{-\beta\varepsilon_i} \to \sum_i 1 = \Omega_{\text{total}}$$

**(c) All states equally probable.**

$$p_i = \frac{e^{-\beta\varepsilon_i}}{q} \to \frac{1}{\Omega_{\text{total}}}$$

The canonical ensemble at infinite temperature reproduces the equal-a-priori-probability postulate — now over *all* energies, not one energy shell.

**(d) Entropy hits its maximum.**

$$S = -k_B\sum_i p_i\ln p_i \to k_B\ln\Omega_{\text{total}}$$

A uniform distribution is the maximum-entropy distribution. Infinite temperature = maximum disorder.

## 3.3 The crucial fork: bounded vs unbounded ladder

### Case A — bounded (two-level system, spins)

$\varepsilon_0 = 0$, $\varepsilon_1 = \varepsilon$:

| Quantity | $T\to\infty$ limit |
|---|---|
| $q$ | $1+1 = \mathbf{2}$ |
| $p_0,\ p_1$ | $\tfrac12,\ \tfrac12$ |
| $\langle E\rangle$ | $\dfrac{0+\varepsilon}{2} = \boldsymbol{\varepsilon/2}$ |
| $S$ | $k_B\ln 2$ |
| $C_V$ | $\to 0$ |

**Everything stays finite.** $\langle E\rangle$ saturates at the plain arithmetic mean $\varepsilon/2$ — *not* infinity — because there is nowhere higher to go. Hence $C_V \to 0$: infinite temperature, zero heat capacity. This falling high-$T$ tail is the **Schottky anomaly**, observed in real paramagnetic spin systems.

Note also: $p_1$ never exceeds $\tfrac12$. **A two-level system can be at most half excited at any positive temperature.**

Probabilities along the way:

| $k_BT$ | $p_0$ | $p_1$ |
|---|---|---|
| $0.1\varepsilon$ | 0.99995 | 0.000045 |
| $\varepsilon$ | 0.731 | 0.269 |
| $100\varepsilon$ | 0.503 | 0.497 |

### Case B — unbounded (particle in a box)

| Quantity | $T\to\infty$ limit |
|---|---|
| $q = V/\Lambda^3 \propto T^{3/2}$ | $\to\infty$ |
| $\Lambda \propto T^{-1/2}$ | $\to 0$ |
| $\langle E\rangle = \tfrac32k_BT$ | $\to\infty$ |
| $S$ | $\to\infty$ |
| $C_V = \tfrac32Nk_B$ | constant |

**Everything diverges** — there are always higher rungs, so energy is absorbed forever at a constant rate, giving the constant classical heat capacity.

**Is the divergence a problem?** No. Observables involve $\ln q$ and its derivatives, which stay well-behaved: $P = Nk_BT/V$, $C_V = \tfrac32Nk_B$. Only $q$ and $S$ grow, and neither is directly measurable — only entropy *differences* are.

## 3.4 High $T$ is the classical limit

Since $\Lambda \to 0$ as $T$ rises:

- wave packets shrink toward points
- $q/N \to \infty$, so $q \gg N$ holds overwhelmingly
- $q^N/N!$ becomes exact
- Bose–Einstein and Fermi–Dirac statistics both collapse onto Maxwell–Boltzmann

## 3.5 What actually happens in reality

$T = \infty$ is a mathematical limit. Long before approaching it the model breaks:

| Scale | What happens |
|---|---|
| few thousand K | molecules dissociate |
| $\sim 10^4$ K | atoms ionise into plasma |
| $\sim 10^{10}$ K | electrons become relativistic, $E = p^2/2m$ fails |
| $\sim 10^{12}$ K | nuclei break up |

Each replaces the energy ladder with a different one.

## 3.6 $\beta$ is the better variable — and negative temperature

$$T:\quad 0 \to 300\ \text{K} \to \infty \qquad\Longleftrightarrow\qquad \beta:\quad \infty \to \text{finite} \to 0$$

$\beta = 0$ is an ordinary point, not a singular one — and $\beta$ can continue to **negative** values. Negative $\beta$ makes $e^{-\beta\varepsilon}$ *grow* with energy: high-energy states become more populated than low ones. That is **population inversion**, the basis of a laser.

So $T=\infty$ is not the hottest possible state — it is the **boundary** between positive and negative temperature. A system at $T = -300$ K is hotter than one at $T = +\infty$: place them in contact and heat flows out of the negative-temperature one.

This exists only for bounded ladders. A particle in a box has infinitely many high-energy states and can never be inverted, so no negative temperature for ordinary translational motion.

## 3.7 Limits summary

| | Bounded (two-level, spins) | Unbounded (translation) |
|---|---|---|
| $q$ at $T\to0$ | 1 | 1 |
| $q$ at $T\to\infty$ | number of states (finite) | $\infty$ |
| $p_i$ at $T\to\infty$ | uniform | uniform |
| $\langle E\rangle$ at $T\to\infty$ | mean of all $\varepsilon_i$ (finite) | $\infty$ |
| $S$ at $T\to\infty$ | $k_B\ln\Omega$ (max) | $\infty$ |
| $C_V$ at $T\to\infty$ | $\to 0$ | constant |
| Negative $T$ possible? | yes | no |

---

<a name="4"></a>

# 4. Why $q \gg N$ justifies dividing by $N!$

## 4.1 What the $N!$ is actually claiming

$q^N$ is a list of labelled assignments: "particle A in state $i$, particle B in state $j$, …"

Dividing by $N!$ claims: **every physical state appears in that list exactly $N!$ times.** That claim is true for some terms and false for others. With $N = 3$ particles A, B, C:

**Case 1 — all in different states** (say 1, 2, 5). The list contains

$$(A1,B2,C5),\ (A1,B5,C2),\ (A2,B1,C5),\ (A2,B5,C1),\ (A5,B1,C2),\ (A5,B2,C1)$$

Six entries — exactly $3! = 6$ — all the same physical situation. **Dividing by $3!$ is exact.** ✓

**Case 2 — two share a state** (states 1, 1, 5). The list contains only

$$(A1,B1,C5),\ (A1,B5,C1),\ (A5,B1,C1)$$

**Three** entries, not six — swapping the two particles already in state 1 changes nothing. Dividing by 6 when the true overcount was 3 is **wrong by a factor of 2.** ✗

**Case 3 — all three in one state.** One entry only; dividing by 6 is wrong by a factor of 6. ✗

So $N!$ is exact for terms with no shared states and wrong otherwise. Everything hinges on how often sharing happens.

## 4.2 The physical meaning of $q \gg N$

$$\frac{q}{N} = \text{available single-particle states per particle}, \qquad \frac{N}{q} = \langle n\rangle = \text{average particles per state}$$

**$q \gg N$ means the average occupancy of any single-particle state is far below 1.** States sit overwhelmingly empty, so two particles almost never land in the same one, so almost every term is Case 1.

## 4.3 The cinema analogy

$q$ = seats, $N$ = people, one single-particle state = one seat.

- **100 people, 110 seats.** Nearly every seat taken; sharing is constant. $N!$ fails badly.
- **100 people, $10^9$ seats.** Everyone wanders into their own seat with room to spare. Two people choosing the same seat is a freak event. Every arrangement is Case 1, so $N!$ counts perfectly.

For argon at 300 K in 1 cm³:

$$\frac{q}{N} = \frac{2.4\times10^{26}}{2.7\times10^{19}} \approx 10^{7}$$

**Ten million empty quantum states per atom.** A gas is not a crowd — it is a near-vacuum in state space.

## 4.4 The same statement in phase space

$$\Lambda_{\text{Ar}}(300\ \text{K}) = 1.6\times10^{-11}\ \text{m} = 0.16\ \text{Å}$$

$$\text{mean spacing} = \left(\frac{V}{N}\right)^{1/3} = \left(\frac{10^{-6}}{2.7\times10^{19}}\right)^{1/3} \approx 3.3\times10^{-9}\ \text{m} = 33\ \text{Å}$$

Each atom is a fuzzy quantum blob 0.16 Å across, with its nearest neighbour 33 Å away — a ratio of $\sim$200 in length, hence $\sim10^7$ in volume. **The blobs never touch.** Because they never overlap, particles can in principle be told apart by position, they behave as if distinguishable, and $N!$ is a clean exact permutation count.

$$\boxed{\;q \gg N \quad\Longleftrightarrow\quad \Lambda \ll \text{interparticle spacing} \quad\Longleftrightarrow\quad \text{wave packets don't overlap}\;}$$

## 4.5 A subtlety: huge number, tiny fraction

Objection: with $N = 2.7\times10^{19}$ and $q = 2.4\times10^{26}$, the birthday-problem estimate gives

$$\frac{N^2}{2q} \approx 1.5\times10^{12}$$

coincident pairs — an enormous number. How can the approximation be good?

**Resolution: the number is huge but the fraction is tiny.** Particles involved in a coincidence:

$$\frac{2\times1.5\times10^{12}}{2.7\times10^{19}} \approx 10^{-7} = \frac{N}{q}$$

One atom in ten million. Free energy is **extensive** ($\ln Q \propto N$), so only the *fractional* error matters:

$$\text{relative error in }\ln Q \;\sim\; \frac{N}{2q} \approx 5\times10^{-8}$$

consistent with the exact fugacity expansion for an ideal Bose gas, whose first quantum correction to $PV/k_BT$ is $z/2^{5/2}$ with $z \approx N/q$.

> **The quantity that must be small is $N/q$, not $N^2/2q$.** $N^2/2q$ is the absolute count of coincidences and can be large; $N/q$ is the fraction of particles affected, and it is what controls the error in all thermodynamic quantities.

## 4.6 Where it fails

| System | $\Lambda$ | spacing | $N/q = \langle n\rangle$ | Consequence |
|---|---|---|---|---|
| Ar gas, 300 K | 0.16 Å | 33 Å | $10^{-7}$ | classical ✓ $q^N/N!$ excellent |
| Liquid He-4, 4 K | 4.4 Å | ~3.6 Å | $\sim 1$ | blobs overlap → Bose–Einstein statistics, superfluidity |
| Electrons in copper | 43 Å | ~2.3 Å | $\sim 10^{4}$ | $10^4$ electrons per state is impossible for fermions → Fermi sea |

## 4.7 Connecting back to temperature

Since $q \propto V T^{3/2}$:

- **heat the gas** → $q$ grows → $q/N$ grows → *more* classical
- **expand it** (lower density) → $q$ grows → *more* classical
- **cool or compress it** → $q$ shrinks toward $N$ → quantum statistics take over

That is exactly why helium becomes superfluid at 4 K and not at 300 K: cooling shrinks $q$ until states become scarce enough that particles are forced to share them.

## 4.8 The one-paragraph version

> $q^N$ counts labelled assignments. Dividing by $N!$ assumes every physical state appears $N!$ times, which is exactly true only when no two particles share a single-particle state. $q/N$ is the number of states available per particle; when it is enormous ($10^7$ for ordinary argon), states are essentially always empty, sharing essentially never happens, and $N!$ is essentially exact. Geometrically: each particle's quantum blob of size $\Lambda$ is far smaller than the distance to its neighbours, so the wave packets never touch.

---

<a name="5"></a>

# 5. Practice problems

## Conceptual

**C1.** Eq. 1.39 says $P = \langle -\partial E_j/\partial V\rangle$. Explain in words why a quantum system in a box exerts pressure at all, even for a single particle in its ground state at $T = 0$.

**C2.** In §1.6 the factor $(2\pi m/\beta h^2)^{3/2}$ cancelled entirely between numerator and $Q$. Which physical constants disappeared with it, and why is it satisfying that the final answer contains neither $h$ nor $m$?

**C3.** At $T\to 0$, why is $q \to 1$ rather than $0$? Identify precisely which term survives and why.

**C4.** For a two-level system $\langle E\rangle \to \varepsilon/2$ as $T\to\infty$, not $\varepsilon$. Explain physically why it can never reach $\varepsilon$.

**C5.** $C_V \to 0$ at both $T\to0$ and $T\to\infty$ for a two-level system, so it must peak in between. Roughly at what $k_BT$ would you expect the peak, and why?

**C6.** For $N=3$, $N!$ is exact when all particles are in different states, over-divides by 2 when two share, and by 6 when all three share. Explain why the error grows with the degree of sharing.

**C7.** Argon atoms in a crystal are identical to argon atoms in the vapour above it. Why does the crystal get $q^N$ and the vapour $q^N/N!$?

## Numerical

**N1.** For photons in a box, $E \propto V^{-1/3}$ rather than $V^{-2/3}$.
(a) Repeat §1.3 and show $-\partial E/\partial V = \tfrac13 E/V$.
(b) Deduce the relation between $P$, $E$ and $V$.
(c) Compare with the ideal gas result and explain the physical origin of the difference.

**N2.** Verify $PV = \tfrac23\langle E\rangle$ numerically for 1 mole of argon at 300 K: compute $\langle E\rangle = \tfrac32Nk_BT$, then $P$ for $V = 24.6$ L, and check against $PV = Nk_BT$.

**N3.** Two-level system, $\varepsilon_0 = 0$, $\varepsilon_1 = \varepsilon$. Compute $q$ at $k_BT = 0.1\varepsilon$, $\varepsilon$, and $100\varepsilon$, and state how many states are effectively accessible in each case. Which of the three is the coldest?

**N4.** Same system: compute $\langle E\rangle = \dfrac{\varepsilon\,e^{-x}}{1+e^{-x}}$ with $x = \varepsilon/k_BT$ at $x = 10$, $1$, and $0.01$. Confirm the $T\to\infty$ limit is $\varepsilon/2$.

**N5.** Three-level system, $\varepsilon = 0,\ \varepsilon,\ 2\varepsilon$. Write all three terms of $q$ and evaluate at $x = 0.01$ (very hot) and $x = 20$ (very cold). Confirm $q\to3$ and $q\to1$, and identify which term is responsible for each limit.

**N6.** A gas is heated from 300 K to 900 K at constant volume.
(a) By what factor does $q$ change?
(b) By what factor does $\Lambda$ change?
(c) If it was marginally quantum at 300 K with $q/N = 3$, is it safely classical at 900 K?

**N7.** Water vapour at 400 K and 1 atm: $m = 18$ u; number density $n = P/k_BT$.
(a) Compute $\Lambda$.
(b) Compute the mean spacing $n^{-1/3}$.
(c) Form $N/q = n\Lambda^3$ and judge whether $q^N/N!$ is safe.

---

## Constants

| Symbol | Value |
|---|---|
| $k_B$ | $1.381\times10^{-23}$ J/K $= 8.617\times10^{-5}$ eV/K |
| $h$ | $6.626\times10^{-34}$ J·s |
| $\hbar$ | $1.055\times10^{-34}$ J·s |
| $N_A$ | $6.022\times10^{23}$ mol$^{-1}$ |
| 1 u | $1.661\times10^{-27}$ kg |
| $k_BT$ at 300 K | $4.14\times10^{-21}$ J $= 0.02585$ eV |
| 1 cm$^{-1}$ | $1.986\times10^{-23}$ J |
