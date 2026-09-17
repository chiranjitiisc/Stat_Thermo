# The Classical Limit and the Classical Partition Function

**Companion notes — Part III**

*Contents*

1. [Why a classical formulation is needed](#1)
2. [The Hamiltonian, generalized coordinates and momenta](#2)
3. [From sums over states to phase-space integrals](#3)
4. [The general classical $Q_{NVT}$: $h^{sN}$, $N!$ and $\sigma$](#4)
5. [Degrees of freedom, phase-space elements, and the unit Jacobian](#5)
6. [Three worked examples](#6)
7. [Interactions: the configurational integral](#7)
8. [What the classical limit *is*](#8)
9. [Characteristic temperatures](#9)
10. [Why each degree of freedom has its own $q$](#10)
11. [Equipartition — the crown jewel of the classical limit](#11)
12. [What we gain, what we lose, and the practical recipe](#12)
13. [Application: CrCl₃ at deposition temperature](#13)
14. [Errata and cautions](#14)
15. [Practice problems](#15)

---

<a name="1"></a>

# 1. Why a classical formulation is needed

Every partition function derived so far came from a solved Schrödinger equation:

| System | Energy levels | Describes |
|---|---|---|
| Particle in a box | $\dfrac{h^2}{8mL^2}(n_x^2+n_y^2+n_z^2)$ | ideal gas, translation |
| Harmonic oscillator | $\left(n+\tfrac12\right)h\nu$ | crystals (Einstein model), vibration |
| Rigid rotor | $\dfrac{h^2}{8\pi^2I}J(J+1)$ | rotating diatomics |

They share one feature: **each is a single particle in an external potential, with no interactions between particles.** That is the only reason exact eigenvalues exist.

Now ask for real matter — argon atoms attracting one another, a liquid, a nucleating cluster. The Schrödinger equation for $10^{23}$ mutually interacting particles has no solution even in principle. **There are no energy levels to sum over.** The quantum route dead-ends.

The classical route asks for something different: not eigenvalues, but the potential energy function

$$U(\mathbf{r}_1,\mathbf{r}_2,\ldots,\mathbf{r}_N)$$

**That you can always write down** — a Lennard-Jones form, a classical force field, or a machine-learned potential such as MACE.

> **The step from energy levels to phase-space integrals is what makes interacting systems computable.** It converts an impossible eigenvalue problem into a hard-but-samplable integral.

---

<a name="2"></a>

# 2. The Hamiltonian, generalized coordinates and momenta

## 2.1 Kinetic plus potential

$$H = \frac{1}{2}\sum_{i=1}^{N}m_i\left(\dot x_i^2+\dot y_i^2+\dot z_i^2\right) + U(x_1,y_1,z_1,\ldots,x_N,y_N,z_N)$$

with $\dot x_i = dx_i/dt$. Using $p_{x_i} = m_i\dot x_i$ and $\tfrac12m\dot x^2 = p_x^2/2m$:

$$\boxed{\;H(\mathbf{p},\mathbf{q}) = \frac{1}{2m}\sum_{i=1}^{N}\left(p_{x_i}^2+p_{y_i}^2+p_{z_i}^2\right) + U(\mathbf{r}_1,\ldots,\mathbf{r}_N)\;}$$

## 2.2 Generalized coordinates

A **generalized coordinate** $q_i$ is any convenient variable locating the system — a Cartesian component, an angle, a bond length. Its **conjugate momentum** comes from the Lagrangian $L = T - U$:

$$p_i = \frac{\partial L}{\partial\dot q_i}$$

| Coordinate | Conjugate momentum | Units |
|---|---|---|
| $x$ (Cartesian) | $p_x = m\dot x$ — linear momentum | kg·m/s |
| $\theta$ (angle) | $p_\theta = I\dot\theta$ — **angular** momentum | kg·m²/s |

## 2.3 A consistency check that explains everything to come

The two momenta have *different units*. Does that break anything? No — and here is why:

$$[p_x][x] = \frac{\text{kg·m}}{\text{s}}\times\text{m} = \text{J·s}$$
$$[p_\theta][\theta] = \frac{\text{kg·m}^2}{\text{s}}\times 1 = \text{J·s}$$

> **Every conjugate pair $(q_i,p_i)$ has a product with units of *action*, J·s — whatever the coordinate.** And $h$ has units J·s.

That is not a coincidence. It is exactly why dividing by **one factor of $h$ per degree of freedom** always fixes the dimensions, in any coordinate system. It is also why the formalism insists on momenta rather than velocities: $[\dot\theta][\theta] = \text{s}^{-1}$, which is not action.

---

<a name="3"></a>

# 3. From sums over states to phase-space integrals

## 3.1 The naive proposal

$$q = \sum_j e^{-\beta E_j} \;\longrightarrow\; q_{class} \approx \int\!\cdots\!\int e^{-\beta H(\mathbf{p},\mathbf{q})}\,d\mathbf{p}\,d\mathbf{q}$$

Carry it out for one particle in a box, where $H = (p_x^2+p_y^2+p_z^2)/2m$ inside and $\infty$ outside.

**Position part** — the integrand is 1 inside, 0 outside:

$$\int_0^L\!\!\int_0^L\!\!\int_0^L dx\,dy\,dz = L^3 = V$$

**Momentum part** — three identical Gaussians. Using $\int_{-\infty}^{\infty}e^{-ax^2}dx = \sqrt{\pi/a}$ with $a = \beta/2m$:

$$\int_{-\infty}^{\infty}e^{-\beta p^2/2m}dp = \sqrt{\frac{2\pi m}{\beta}} = \sqrt{2\pi mk_BT}$$

(Limits $-\infty$ to $+\infty$: momentum is signed and unbounded.) Hence

$$q_{class} = V\left(2\pi mk_BT\right)^{3/2}$$

## 3.2 Two things are wrong

**(a) Wrong dimensions.** A partition function is a pure number, but

$$[V]\left[(2\pi mk_BT)^{3/2}\right] = \text{m}^3\times\left(\frac{\text{kg·m}}{\text{s}}\right)^3 = (\text{J·s})^3$$

Action cubed. Something with units $h^3$ must divide it.

**(b) Comparison with quantum mechanics.** From the box levels, $q_{tr} = V(2\pi mk_BT)^{3/2}/h^3$. The classical result is the same thing **missing exactly $h^3$**.

## 3.3 The fix, and why it is physical

Beyond the dimensional argument, there is a derivation.

**Claim: one quantum state occupies phase-space volume $h$ per degree of freedom.**

*Proof from the 1-D box.* Allowed momenta are $p_n = nh/2L$ (from $\lambda = 2L/n$ and $p = h/\lambda$), so consecutive states are spaced by $\Delta p = h/2L$. The number of states in a momentum window $dp$ is

$$\frac{dp}{\Delta p} = \frac{2L\,dp}{h}$$

The phase-space area covered is (length $L$) × (momentum range $2\,dp$, both signs) $= 2L\,dp$. Divide:

$$\frac{\text{phase-space area}}{\text{number of states}} = \frac{2L\,dp}{2L\,dp/h} = h \qquad\blacksquare$$

So the correct translation is not "sum → integral" but

$$\boxed{\;\sum_{\text{states}} \;\longrightarrow\; \frac{1}{h^{s}}\int d\mathbf{p}\,d\mathbf{q}\;}$$

**The integral measures phase-space volume; dividing by $h^s$ converts volume into a count of states**, which is what a sum over states delivers. This is the uncertainty principle doing bookkeeping: you cannot resolve phase space more finely than $\Delta q\,\Delta p \sim h$, so counting states inside such a cell is meaningless.

$h$ is genuinely quantum — classical mechanics can never produce it. It must be imported.

With it:

$$q_{class} = \frac{1}{h^3}\int\!\cdots\!\int e^{-\beta H}\,dp_xdp_ydp_z\,dx\,dy\,dz = \frac{V}{\Lambda^3}, \qquad \Lambda = \frac{h}{\sqrt{2\pi mk_BT}}$$

matching the quantum result exactly.

---

<a name="4"></a>

# 4. The general classical $Q_{NVT}$

$$\boxed{\;Q_{NVT} = \frac{1}{\sigma^N N!\,h^{sN}}\int\!\cdots\!\int e^{-\beta H(\mathbf{p},\mathbf{q})}\,d\mathbf{p}^{sN}\,d\mathbf{q}^{sN}\;}$$

Each denominator factor corrects one kind of overcounting:

| Factor | Corrects | Origin |
|---|---|---|
| $h^{sN}$ | continuous phase space has no natural unit of counting | uncertainty principle; $s$ degrees of freedom × $N$ molecules |
| $N!$ | permuting identical **molecules** gives the same state | indistinguishability of whole particles |
| $\sigma^N$ | rotating one molecule onto itself gives the same state | indistinguishability of atoms *within* a molecule |

**$N!$ and $\sigma$ are the same idea at two scales.**

- $N!$: you cannot tell molecule 1 from molecule 2.
- $\sigma$: you cannot tell the two nitrogen atoms in one N₂ apart, so orientations related by a 180° flip are one state, not two.

$$\sigma = \begin{cases} 1 & \text{heteronuclear diatomic (HCl, CO)}\\ 2 & \text{homonuclear diatomic (N}_2,\text{ O}_2,\text{ H}_2)\\ 2 & \text{H}_2\text{O}\\ 3 & \text{NH}_3\\ 12 & \text{CH}_4,\ \text{benzene} \end{cases}$$

**No $N!$ for localised particles.** Atoms in a crystal are labelled by their lattice sites, hence distinguishable, hence $Q = q^N$ with no factorial. This is essential for getting the Einstein crystal right (§6.2).

---

<a name="5"></a>

# 5. Degrees of freedom, phase-space elements, and the unit Jacobian

## 5.1 Counting $s$

$s$ = number of independent coordinates specifying one molecule's configuration.

| Molecule type | $s$ | Breakdown | $\sigma$ |
|---|---|---|---|
| Monatomic (Ar, He) | 3 | 3 translation | 1 |
| Rigid linear (N₂, CO₂, HCl) | 5 | 3 translation + **2** rotation | 2 or 1 |
| Rigid nonlinear (H₂O, CrCl₃) | 6 | 3 translation + 3 rotation | 2, 3, … |
| Fully flexible, $n$ atoms | $3n$ | all Cartesian coordinates | — |

**Why a linear molecule gets only 2 rotations.** Rotation requires an axis. A dumbbell has two independent axes perpendicular to the bond; rotation *about* the bond axis moves nothing, since the nuclei are points on that line. A bent molecule has no such special axis and gets all 3.

## 5.2 Phase-space differential elements

**Monatomic gas** ($s = 3$, $\sigma = 1$):

$$d\mathbf{p}^{3N} = dp_{x_1}dp_{y_1}dp_{z_1}\cdots dp_{x_N}dp_{y_N}dp_{z_N}$$
$$d\mathbf{q}^{3N} = dx_1dy_1dz_1\cdots dx_Ndy_Ndz_N$$

**Rigid homonuclear diatomic** ($s = 5$, $\sigma = 2$):

$$d\mathbf{p}^{5N} = dp_{X_1}dp_{Y_1}dp_{Z_1}\,dp_{\theta_1}dp_{\phi_1}\cdots$$
$$d\mathbf{q}^{5N} = dX_1dY_1dZ_1\,d\theta_1\,d\phi_1\cdots$$

Reading the coordinates: $(X,Y,Z)$ is the **centre of mass** with $p_X = M\dot X$ ($M = m_1+m_2$); $(\theta,\phi)$ is the **orientation** of the bond axis, with conjugate **angular** momenta $p_\theta$, $p_\phi$.

## 5.3 "The Jacobian of transformation is unity"

### The worry

Changing variables in any multiple integral normally requires a Jacobian:

$$\int f\,dx\,dy = \int f\left|\frac{\partial(x,y)}{\partial(u,v)}\right|du\,dv$$

(e.g. $dx\,dy = r\,dr\,d\theta$ in polar coordinates). So switching from Cartesian to centre-of-mass-plus-angles should produce something messy.

### The answer

**No — provided you transform coordinates and their *conjugate momenta* together.** Such a transformation is **canonical**, and canonical transformations have Jacobian exactly 1:

$$dp_x\,dp_y\,dp_z\,dx\,dy\,dz = dp_X\,dp_Y\,dp_Z\,dp_\theta\,dp_\phi\cdots$$

This is essentially **Liouville's theorem** — phase-space volume is invariant. It lets you choose whichever coordinates make the problem easy (angles for a rotor, normal modes for a crystal, a reaction coordinate for a barrier) without ever tracking a Jacobian.

### The trap

**Unit Jacobian holds for $(q,p)$, never for $(q,\dot q)$.**

For rotation $p_\theta = I\dot\theta$, so $dp_\theta = I\,d\dot\theta$ — you would drop a factor $I$. Worse, $p_\phi = I\sin^2\theta\,\dot\phi$, so you would drop a **$\theta$-dependent** factor $I\sin^2\theta$ and get a genuinely wrong answer.

> This is the deep reason the whole Hamiltonian formalism is built on momenta: **only in $(q,p)$ variables is phase-space volume coordinate-independent.**

---

<a name="6"></a>

# 6. Three worked examples

## 6.1 Translation (done in §3.3)

$$q_{tr} = \frac{V}{\Lambda^3} = V\left(\frac{2\pi mk_BT}{h^2}\right)^{3/2}$$

## 6.2 The harmonic oscillator

$$H(p,x) = \frac{p^2}{2\mu} + \frac{k_sx^2}{2}$$

with $\mu$ the reduced mass and $k_s$ the spring constant. One degree of freedom → divide by $h^1$:

$$q_{vib} = \frac{1}{h}\int_{-\infty}^{\infty}\!\!\int_{-\infty}^{\infty} e^{-\beta\left(\frac{p^2}{2\mu}+\frac{k_sx^2}{2}\right)}dp\,dx = \frac{1}{h}\underbrace{\int e^{-\beta p^2/2\mu}dp}_{\text{momentum}}\underbrace{\int e^{-\beta k_sx^2/2}dx}_{\text{position}}$$

**Note the difference from the box:** here the *position* integral is also a Gaussian, because the particle sits in a well rather than a flat box.

$$\int e^{-\beta p^2/2\mu}dp = \sqrt{\frac{2\pi\mu}{\beta}}, \qquad \int e^{-\beta k_sx^2/2}dx = \sqrt{\frac{2\pi}{\beta k_s}}$$

$$q_{vib} = \frac{1}{h}\sqrt{\frac{2\pi\mu}{\beta}}\sqrt{\frac{2\pi}{\beta k_s}} = \frac{1}{h}\cdot\frac{2\pi}{\beta}\sqrt{\frac{\mu}{k_s}}$$

With $\nu = \dfrac{1}{2\pi}\sqrt{\dfrac{k_s}{\mu}}$, so $\sqrt{\mu/k_s} = \dfrac{1}{2\pi\nu}$:

$$\boxed{\;q_{vib} = \frac{1}{\beta h\nu} = \frac{k_BT}{h\nu}\;}$$

### Check against quantum mechanics

Exact (measuring from the ground state): $q_{vib}^{QM} = \dfrac{1}{1-e^{-\beta h\nu}}$. At high $T$, $\beta h\nu\to0$ and $1-e^{-x}\approx x$, so

$$q_{vib}^{QM} \to \frac{1}{\beta h\nu} = \frac{k_BT}{h\nu} \quad\checkmark$$

**The classical phase-space result equals the high-temperature limit of the quantum result.** Note also what is absent: **no zero-point energy.** A classical oscillator can sit still at the bottom of the well; a quantum one cannot.

### The Einstein crystal

$N$ atoms each vibrating in 3 directions = $3N$ oscillators. Atoms are **localised**, hence distinguishable, hence **no $N!$**:

$$Q_{NVT} = q_{vib}^{3N} = \left(\frac{k_BT}{h\nu}\right)^{3N}$$

$$\ln Q = -3N\ln(\beta h\nu) \;\Rightarrow\; \langle E\rangle = -\frac{\partial\ln Q}{\partial\beta} = \frac{3N}{\beta} = 3Nk_BT \;\Rightarrow\; C_V = 3Nk_B$$

**Dulong–Petit** ✓ — and it only comes out right *because* the $N!$ was omitted.

**Validity warning.** $q_{vib} = k_BT/h\nu$ needs $h\nu \ll k_BT$. For a mode at 400 cm⁻¹ ($h\nu = 7.95\times10^{-21}$ J) at 300 K ($k_BT = 4.14\times10^{-21}$ J):

$$q_{vib} = \frac{4.14}{7.95} = 0.52$$

**Below 1 — impossible**, since $q$ counts accessible states. Molecular vibrations are *not* classical at room temperature.

## 6.3 The rigid rotor via phase space

The best validation of the whole formalism: it reproduces the rotor result with no mention of $J$, $m_J$ or $2J+1$.

$$H_{rot} = \frac{p_\theta^2}{2I} + \frac{p_\phi^2}{2I\sin^2\theta}$$

Two degrees of freedom → divide by $h^2$:

$$q_{rot} = \frac{1}{h^2}\int_0^{2\pi}\!\!\int_0^{\pi}\!\!\int_{-\infty}^{\infty}\!\!\int_{-\infty}^{\infty} e^{-\beta H_{rot}}\,dp_\theta\,dp_\phi\,d\theta\,d\phi$$

**Momentum integrals:**

$$\int e^{-\beta p_\theta^2/2I}dp_\theta = \sqrt{\frac{2\pi I}{\beta}}$$
$$\int e^{-\beta p_\phi^2/2I\sin^2\theta}dp_\phi = \sqrt{\frac{2\pi I\sin^2\theta}{\beta}} = \sin\theta\sqrt{\frac{2\pi I}{\beta}}$$

**Angle integrals** — the $\sin\theta$ that just appeared makes them elementary:

$$\int_0^{\pi}\sin\theta\,d\theta = 2, \qquad \int_0^{2\pi}d\phi = 2\pi$$

Assemble:

$$q_{rot} = \frac{1}{h^2}\cdot\frac{2\pi I}{\beta}\cdot 2\cdot 2\pi = \frac{8\pi^2Ik_BT}{h^2}$$

$$\boxed{\;q_{rot} = \frac{8\pi^2Ik_BT}{\sigma h^2} = \frac{T}{\sigma\Theta_r}\;}$$

Exactly the high-temperature rigid-rotor result. Two things worth savouring:

1. **The $2J+1$ degeneracy never appeared**, yet the answer is right. Classically, "more orientations available at higher angular momentum" is encoded in the *volume* of phase space rather than a discrete counting factor. **Quantum degeneracy and classical phase-space volume are the same physics in two languages.**
2. **The $\sin\theta$ emerged from the momentum integral**, not from the angle measure — §5.3's trap in action.

---

<a name="7"></a>

# 7. Interactions: the configurational integral

Now the payoff. With $U \neq 0$:

$$Q_{NVT} = \frac{1}{N!h^{3N}}\int e^{-\beta\left[\sum_i \mathbf{p}_i^2/2m + U(\mathbf{r}^N)\right]}d\mathbf{p}^{3N}d\mathbf{r}^{3N}$$

Since $e^{A+B}=e^Ae^B$, and the kinetic part has no positions while $U$ has no momenta, it **splits**:

$$Q_{NVT} = \underbrace{\frac{1}{N!h^{3N}}\left(2\pi mk_BT\right)^{3N/2}}_{\text{momentum part — always exact}}\times\underbrace{\int e^{-\beta U}d\mathbf{r}^{3N}}_{\text{configurational integral }Z}$$

$$\boxed{\;Q_{NVT} = \frac{Z_{NVT}}{N!\,\Lambda^{3N}}, \qquad Z_{NVT} = \int e^{-\beta U(\mathbf{r}^N)}\,d\mathbf{r}_1\cdots d\mathbf{r}_N\;}$$

**The momentum half is done exactly, once and for all, regardless of interactions.** All the difficulty of real matter sits in $Z$ — and $Z$ requires **only $U$**, no eigenvalues.

Consequences for simulation:

- **Monte Carlo** samples $e^{-\beta U}$ over configurations and never touches momenta — the $\Lambda^{-3N}$ is a constant that cancels from every positional average. This is why MC has no time and no velocities yet gives correct thermodynamics.
- **Molecular dynamics** carries momenta, but their distribution is the analytically known Gaussian above. They generate dynamics, not new thermodynamics.
- **Free-energy methods** (umbrella sampling, metadynamics, thermodynamic integration) are all schemes for evaluating $Z$ where direct sampling fails.

**Ideal-gas check:** $U = 0 \Rightarrow Z = V^N \Rightarrow Q = \frac{1}{N!}(V/\Lambda^3)^N$ ✓

---

<a name="8"></a>

# 8. What the classical limit *is*

## 8.1 The one idea

Quantum mechanics says energy comes in discrete levels. The classical limit is the regime where **those levels are packed so closely that the discreteness is invisible**.

$$\boxed{\;\Delta\varepsilon \ll k_BT \quad\Longrightarrow\quad \text{classical}\;}$$

**Why this comparison?** $k_BT$ is the size of a typical thermal kick. If one kick spans thousands of levels, the system cannot tell that levels exist. If one kick cannot even reach the first excited state, discreteness dominates.

*Image:* a staircase. If your stride is far longer than one step, it is a ramp. If shorter, it is unmistakably a staircase. $k_BT$ is the stride; $\Delta\varepsilon$ is the step.

## 8.2 Three equivalent statements

**(a) Energy version — $\Delta\varepsilon \ll k_BT$.** The primary statement.

**(b) Length version — $\Lambda \ll$ interparticle spacing**, where $\Lambda = h/\sqrt{2\pi mk_BT}$ is the particle's quantum size. When wave packets never overlap, particles can be told apart by position and behave like classical objects.

*Same statement:* small $\Lambda$ means heavy or hot, which is exactly what makes translational levels dense.

**(c) Action version — typical action $\gg h$.** A system is classical when $S = \oint p\,dq \gg h$.

*Same statement:* for a box, $p_n = nh/2L$, so $S \sim nh/2$, and $S \gg h$ means $n \gg 1$. Argon in a 1 cm box at 300 K sits at $n \sim 7\times10^8$. **Enormous quantum numbers = classical behaviour** — the Bohr correspondence principle.

*Formally* the classical limit is $h\to0$. Since $h$ is fixed in nature, this means "$h$ is negligible compared with the action of this particular motion."

---

<a name="9"></a>

# 9. Characteristic temperatures

## 9.1 Definition and meaning

$$\boxed{\;\Theta = \frac{\Delta\varepsilon}{k_B}\;}$$

It converts an **energy gap into a temperature**, so the quantum gap can be compared directly with the temperature you control.

**$\Theta$ is the switch-on temperature for that mode:**

$$T \ll \Theta: \;\textbf{frozen} \qquad T \approx \Theta: \;\textbf{waking up} \qquad T \gg \Theta: \;\textbf{fully active (classical)}$$

- **Frozen** — thermal kicks cannot reach the first excited state. Everything sits in the ground state, $q \approx 1$, the mode contributes nothing to $E$ or $C_V$. It might as well not exist.
- **Active** — thermal energy spans many rungs, $q \gg 1$, equipartition applies, the mode contributes $\tfrac12k_B$ per quadratic term.

## 9.2 How each $\Theta$ is calculated

### Vibration — the cleanest

$$\varepsilon_n = \left(n+\tfrac12\right)h\nu \;\Rightarrow\; \Delta\varepsilon = h\nu \;\text{(uniform, no ambiguity)}$$

$$\boxed{\;\Theta_{vib} = \frac{h\nu}{k_B} = \frac{hc\tilde\nu}{k_B}\;}$$

With $\dfrac{hc}{k_B} = \dfrac{(6.626\times10^{-34})(2.998\times10^{10}\ \text{cm/s})}{1.381\times10^{-23}} = 1.4388$ cm·K:

$$\boxed{\;\Theta_{vib}\,[\text{K}] = 1.4388 \times \tilde\nu\,[\text{cm}^{-1}]\;}$$

**Memorise this** — it turns any IR or Raman peak straight into a switch-on temperature.

### Rotation

$$\varepsilon_J = \frac{h^2}{8\pi^2I}J(J+1)$$

Spacing is *not* uniform ($\varepsilon_{J+1}-\varepsilon_J \propto 2(J+1)$), so we use the natural energy unit of the ladder:

$$\boxed{\;\Theta_r = \frac{h^2}{8\pi^2Ik_B}\;}, \qquad I = \mu l^2, \quad \mu = \frac{m_1m_2}{m_1+m_2}$$

(The actual $J{=}0\to1$ gap is $2k_B\Theta_r$; the 2 is absorbed by convention.)

**Spectroscopic shortcut:** microwave spectra report $B = h/(8\pi^2Ic)$ in cm⁻¹, and

$$\Theta_r\,[\text{K}] = 1.4388 \times B\,[\text{cm}^{-1}]$$

— the *same* conversion factor. For N₂, $B = 1.998$ cm⁻¹ → $\Theta_r = 2.87$ K ✓

### Translation

$$\boxed{\;\Theta_{tr} = \frac{h^2}{8mL^2k_B}\;}$$

The only $\Theta$ that depends on container size.

### Electronic

$$\Theta_{el} = \frac{\Delta E_{el}}{k_B}, \qquad \Theta_{el}\,[\text{K}] \approx 11{,}600 \times \Delta E\,[\text{eV}]$$

**Handy rule: 1 eV ↔ 11,600 K.**

## 9.3 Worked: all four for N₂

**Translation** ($m = 28.01$ u $= 4.652\times10^{-26}$ kg, $L = 1$ cm):

$$\Theta_{tr} = \frac{4.390\times10^{-67}}{8(4.652\times10^{-26})(10^{-4})(1.381\times10^{-23})} = \frac{4.390\times10^{-67}}{5.140\times10^{-52}} = 8.5\times10^{-16}\ \text{K}$$

**Rotation** ($\mu = 14.00$ u $= 1.163\times10^{-26}$ kg, $l = 1.098$ Å):

$$I = \mu l^2 = 1.40\times10^{-46}\ \text{kg m}^2$$
$$\Theta_r = \frac{4.390\times10^{-67}}{(78.96)(1.40\times10^{-46})(1.381\times10^{-23})} = 2.87\ \text{K}$$

**Vibration** ($\tilde\nu = 2359$ cm⁻¹): $\;\Theta_{vib} = 1.4388\times2359 = 3394$ K

**Electronic** ($\Delta E \approx 6.2$ eV): $\;\Theta_{el} = 11600\times6.2 = 7.2\times10^{4}$ K

### The result

| Mode | $\Theta$ | $T/\Theta$ at 300 K | Status |
|---|---|---|---|
| Translation | $8.5\times10^{-16}$ K | $3.5\times10^{17}$ | fully active |
| Rotation | 2.87 K | 105 | fully active |
| Vibration | 3394 K | 0.088 | **frozen** |
| Electronic | 72,000 K | 0.004 | **frozen** |

**Twenty-one orders of magnitude, in one molecule.** "Is this system classical?" is never a yes/no question about a system — it is a separate question for every degree of freedom.

## 9.4 Why the numbers differ so wildly

Two distinct scalings are at work.

**Translation and rotation:** $\Theta \propto \dfrac{1}{(\text{mass})\times(\text{length})^2} = \dfrac{1}{\text{moment of inertia}}$

$$\frac{\Theta_{tr}}{\Theta_r} \sim \left(\frac{1\ \text{Å}}{1\ \text{cm}}\right)^2 = \left(\frac{10^{-10}}{10^{-2}}\right)^2 = 10^{-16}$$

Check: $8.5\times10^{-16}/2.87 = 3\times10^{-16}$ ✓

> **One ratio — a molecule is 1 Å, a container is 1 cm — explains sixteen orders of magnitude.**

**Vibration:** $\Theta_{vib} \propto \sqrt{k_s/\mu}$ — governed by **stiffness over mass**, not by a length. Chemical bonds are very stiff springs, so $\nu \sim 10^{13}$–$10^{14}$ Hz and $\Theta_{vib}$ lands in the thousands of K.

**Rules of thumb for making a mode more classical:** heavier (all modes), larger (translation and rotation), floppier (vibration).

## 9.5 The heat-capacity staircase

$\Theta$ values are directly visible in $C_V(T)$. For a diatomic gas:

$$\frac{C_V}{R}: \quad \underbrace{1.5}_{T \ll \Theta_r} \;\longrightarrow\; \underbrace{2.5}_{\Theta_r \ll T \ll \Theta_{vib}} \;\longrightarrow\; \underbrace{3.5}_{T \gg \Theta_{vib}}$$

Each riser sits at that mode's $\Theta$. **Measured $C_V/R$ for N₂:**

| $T$ | $C_V/R$ | Active modes |
|---|---|---|
| 50 K | 1.5 | translation only |
| 300 K | **2.5** | translation + rotation; vibration frozen |
| 1000 K | 2.7 | vibration waking |
| 3000 K | ~3.4 | approaching full classical |

At room temperature nature gives $2.5R$, not the fully classical $3.5R$. **Classical physics could never explain this** — it was one of the puzzles that forced quantum mechanics into existence. The classical limit's boundaries are printed in thermodynamic data tables.

## 9.6 Getting $\Theta$ in practice

| $\Theta$ | From experiment | From computation |
|---|---|---|
| $\Theta_{vib}$ | IR/Raman peak: $1.4388\times\tilde\nu$ | diagonalise the Hessian (DFT or MACE) |
| $\Theta_r$ | microwave constant: $1.4388\times B$ | optimised geometry → $I$ from masses and coordinates |
| $\Theta_{el}$ | UV–vis edge: $11600\times\Delta E$[eV] | excited-state calculation |
| $\Theta_{tr}$ | never measured — always negligible | — |

---

<a name="10"></a>

# 10. Why each degree of freedom has its own $q$

## 10.1 The answer in one sentence

$q = \sum_{\text{states}}e^{-\beta\varepsilon}$ is nothing but a sum over an energy ladder. **Different motions obey different Schrödinger equations, hence have different ladders**, hence give different $q$. There is one formula and four ladders — not four theories.

## 10.2 The four ladders

| | **Translation** | **Rotation** | **Vibration** | **Electronic** |
|---|---|---|---|---|
| Quantum numbers | $n_x,n_y,n_z$ | $J, m_J$ | $n$ | — |
| Energy | $\frac{h^2}{8mL^2}(n_x^2+n_y^2+n_z^2)$ | $\frac{h^2}{8\pi^2I}J(J+1)$ | $(n+\tfrac12)h\nu$ | irregular |
| Degeneracy | many | $2J+1$ | **1** | $g_0, g_1,\ldots$ |
| Spacing | starts $\approx0$, grows | grows linearly with $J$ | **uniform** | huge |
| $q$ | $V/\Lambda^3$ | $T/\sigma\Theta_r$ | $\dfrac{1}{1-e^{-\Theta_{vib}/T}}$ | $\approx g_0$ |
| Value at 300 K | $10^{26}$ | $10^2$ | $\approx1$ | 1 |

Why each form arises:

- **Translation** — spacing starts near zero and never ends; the sum becomes a smooth integral → a huge number.
- **Rotation** — coarser ladder, but $(2J+1)$ degeneracy piles extra states into each rung → $q \propto T$.
- **Vibration** — evenly spaced, non-degenerate rungs make the sum a plain geometric series, $\sum x^n = 1/(1-x)$:
$$q_{vib} = \sum_{n=0}^{\infty}e^{-n\Theta_{vib}/T} = \frac{1}{1-e^{-\Theta_{vib}/T}}$$
**the only one of the four with an exact closed form**, thanks to uniform spacing.
- **Electronic** — the first excited state is so high that only $g_0$ survives.

## 10.3 Why they multiply

**Step 1 — the Hamiltonian separates.** Different motions use different coordinates and, to good approximation, don't talk to each other:

$$H = H_{tr}(\mathbf{R}) + H_{rot}(\theta,\phi) + H_{vib}(r) + H_{el}$$

**Step 2 — separable $H$ ⟹ energies add:**

$$\varepsilon_{\text{total}} = \varepsilon_{tr}+\varepsilon_{rot}+\varepsilon_{vib}+\varepsilon_{el}$$

**Step 3 — energies add ⟹ exponentials multiply** ($e^{A+B}=e^Ae^B$):

$$q = \sum_{tr}\sum_{rot}\sum_{vib}\sum_{el}e^{-\beta\varepsilon_{tr}}e^{-\beta\varepsilon_{rot}}e^{-\beta\varepsilon_{vib}}e^{-\beta\varepsilon_{el}}$$

Each factor depends on one index only, so each pulls out past the other sums:

$$\boxed{\;q = q_{tr}\,q_{rot}\,q_{vib}\,q_{el}\;}$$

**Same algebra** as $q = q_xq_yq_z$ for the 3-D box and $Q = q^N$ for $N$ independent particles. *Independent pieces always give multiplying partition functions.*

And since $F = -k_BT\ln Q$, multiplying partition functions means **adding free energies**:

$$F = F_{tr}+F_{rot}+F_{vib}+F_{el}$$

which is why thermochemistry tables list separate contributions to $S$ and $C_V$.

## 10.4 Where separation breaks

| Approximation | Assumes | Fails when |
|---|---|---|
| Born–Oppenheimer | electrons follow nuclei instantly | conical intersections, photochemistry |
| Rigid rotor | bond length fixed while tumbling | fast rotation → centrifugal distortion |
| Harmonic oscillator | potential is a perfect parabola | large amplitude, near dissociation → anharmonicity |
| Rot–vib decoupling | $I$ independent of vibrational state | always slightly wrong (constant $\alpha_e$) |

---

<a name="11"></a>

# 11. Equipartition — the crown jewel of the classical limit

**Theorem.** In the classical limit, every term in $H$ that is quadratic in a coordinate or momentum contributes exactly $\tfrac12k_BT$ to the average energy.

**Proof, in three lines.** Suppose $H$ contains $a\xi^2$ (where $\xi$ is any $p$ or $q$). Its factor in $q$ is

$$\int_{-\infty}^{\infty}e^{-\beta a\xi^2}d\xi = \sqrt{\frac{\pi}{\beta a}} \;\propto\; \beta^{-1/2}$$

so $\ln q$ contains $-\tfrac12\ln\beta$, and

$$\langle E\rangle_{\text{that term}} = -\frac{\partial\ln q}{\partial\beta} = \frac{1}{2\beta} = \frac{1}{2}k_BT \qquad\blacksquare$$

**Notice what vanished:** $a$, and with it the mass, spring constant and moment of inertia. The answer doesn't care *what* the term is, only that it is quadratic.

| System | Quadratic terms | $\langle E\rangle$ | $C_V$ |
|---|---|---|---|
| Monatomic gas | 3 momenta | $\tfrac32Nk_BT$ | $\tfrac32Nk_B$ |
| Rigid diatomic | 3 + 2 | $\tfrac52Nk_BT$ | $\tfrac52Nk_B$ |
| Diatomic with vibration | 3 + 2 + 2 | $\tfrac72Nk_BT$ | $\tfrac72Nk_B$ |
| Einstein crystal | $3N$ momenta + $3N$ positions | $3Nk_BT$ | $3Nk_B$ |

**Equipartition is purely classical** — it has no quantum counterpart, and it fails precisely where the classical limit fails. That is why N₂ gives $2.5R$ at 300 K rather than $3.5R$: the two vibrational quadratic terms are frozen out.

---

<a name="12"></a>

# 12. What we gain, what we lose, and the practical recipe

## 12.1 Gains

| Gain | Why it matters |
|---|---|
| **Interactions become tractable** | needs only $U(\mathbf{r}^N)$, no eigenvalues — the reason MD and MC exist |
| **Sums become integrals** | closed forms: $V/\Lambda^3$, $T/\sigma\Theta_r$, $k_BT/h\nu$ |
| **Equipartition** | instant $\langle E\rangle$ and $C_V$ by counting quadratic terms |
| **MD is legal** | Newton's equations reproduce quantum-statistical averages |
| **Momenta separate exactly** | MC can ignore momenta entirely |
| **Universality** | $PV = Nk_BT$ contains neither $h$ nor $m$ |

## 12.2 Losses

| Lost | Consequence |
|---|---|
| Zero-point energy | classical oscillators sit still at $T=0$; matters for isotope effects and absolute free energies |
| Low-$T$ heat capacities | classical $C_V$ is constant; real $C_V\to0$. Debye $T^3$ unreachable |
| The third law | classical $S \to -\infty$ as $T\to0$ |
| Quantum statistics | no BEC, no Fermi sea, no superfluidity |
| Tunnelling | matters for proton transfer, light-atom diffusion |
| Automatic counting | $h^{sN}$, $N!$, $\sigma$ must be inserted by hand |

**The pattern:** the classical limit fails when you go **cold, light, stiff, or dense**. It is safest when you go **hot, heavy, soft, and dilute**.

## 12.3 The hybrid recipe

Nobody uses one framework for everything. Check each degree of freedom against its own $\Theta$:

$$q_{\text{molecule}} = \underbrace{q_{tr}}_{\text{classical}}\times\underbrace{q_{rot}}_{\text{usually classical}}\times\underbrace{q_{vib}}_{\textbf{quantum}}\times\underbrace{q_{el}}_{\textbf{quantum}}$$

| Mode | Treatment at 300 K | Formula |
|---|---|---|
| Translation | classical | $V/\Lambda^3$ |
| Rotation | classical (except H₂, D₂) | $T/\sigma\Theta_r$ |
| Vibration | **quantum** | $\dfrac{e^{-\Theta_{vib}/2T}}{1-e^{-\Theta_{vib}/T}}$ |
| Electronic | **quantum** | usually just $g_0$ |

Every thermochemistry code (Gaussian, VASP, ASE) does exactly this.

## 12.4 Quantum vs classical route — structural comparison

| | Quantum route | Classical route |
|---|---|---|
| Needs | energy eigenvalues $E_j$ | Hamiltonian $H(\mathbf{p},\mathbf{q})$, i.e. just $U$ |
| Form | $\sum_j e^{-\beta E_j}$ | $\dfrac{1}{h^{sN}}\displaystyle\int e^{-\beta H}d\mathbf{p}\,d\mathbf{q}$ |
| Degeneracy | inserted as $\omega_J$ | automatic (phase-space volume) |
| Indistinguishability | automatic in the states | inserted by hand as $N!$, $\sigma$ |
| State counting | automatic (discrete) | inserted by hand as $h^{sN}$ |
| Interactions | impossible beyond a few particles | routine |
| Valid when | always | $h\nu\ll k_BT$, $\Theta_r\ll T$, $\Lambda\ll$ spacing |

> **The classical formulation trades exactness for reach.** It hands back by hand the three things quantum mechanics gave for free ($h$, $N!$, $\sigma$) — and in exchange lets you write a partition function for matter that has no solvable Schrödinger equation.

---

<a name="13"></a>

# 13. Application: CrCl₃ at deposition temperature

Gas-phase CrCl₃ (trigonal planar, 4 atoms → $s = 6$, with $3n-6 = 6$ vibrational modes), at $T = 900$ K:

| Mode | $\Theta$ | $T/\Theta$ at 900 K | Verdict |
|---|---|---|---|
| Translation | $\sim10^{-16}$ K | $10^{19}$ | classical ✓ |
| Rotation ($I \approx 8.6\times10^{-45}$ kg m²) | $\approx0.05$ K | $2\times10^4$ | classical ✓ |
| Bending ($\sim100$ cm⁻¹) | $\approx144$ K | 6.3 | borderline classical |
| Cr–Cl stretch ($\sim400$ cm⁻¹) | $\approx575$ K | 1.6 | **not classical** |

Rotation is far more classical than in N₂ — the molecule is heavy and large, so $I$ is ~60× bigger and $\Theta_r$ ~60× smaller. But the stretching modes sit at $T/\Theta \approx 1.6$, where neither the classical nor the frozen limit applies.

**What is safe:** classical MD with MACE is fully justified for structure and dynamics. Cr (52 u) and Cl (35.5 u) are both heavy, so $\Lambda$ is tiny and nuclear quantum effects on positions are negligible — unlike hydrogen-containing systems. Mechanical averages (forces, RDFs, pressure, Steinhardt order parameters) are unaffected, because classical and quantum momentum distributions give the same positional statistics.

**What is not:** absolute free energies, entropies and nucleation barriers pick up vibrational contributions directly. A CrCl₃ molecule in the vapour and one bound in a cluster have **different vibrational spectra**, so the quantum correction does **not cancel** between the phases.

**Practical fix:** compute vibrational free energies quantum-mechanically from harmonic (or quasi-harmonic) frequencies and add them to the classical MD free energy, rather than letting classical equipartition supply $k_BT$ per mode. For CNT-style barrier calculations this is exactly the kind of term that shifts $\Delta G^*$ enough to matter.

---

<a name="14"></a>

# 14. Errata and cautions

| Location | Issue |
|---|---|
| General $Q_{NVT}$ | Often written $\sigma N!$; should be $\sigma^N N!$ — each molecule carries its own symmetry number |
| Diatomic phase-space element | Sometimes printed as $d\mathbf{q}^{3N}$; must be $d\mathbf{q}^{5N}$ to match $d\mathbf{p}^{5N}$ |
| $q_{vib}$ derivation | Position integral sometimes written $\int e^{-\beta k_sx^2/2}dq$ — same variable as $x$, notation drift only |
| Einstein crystal $Q = q_{vib}^{3N}$ | Correct, but note explicitly there is **no $N!$** because oscillators are localised and hence distinguishable |
| Rigid rotor $q_{rot}$ | Many texts omit $\sigma$; for N₂ and O₂ the correct result is $T/2\Theta_r$ |
| Throughout | Classical results are high-$T$ limits. Always verify $h\nu \ll k_BT$ and $\Theta_r \ll T$ before using them |

---

<a name="15"></a>

# 15. Practice problems

## Conceptual

**C1.** Classical mechanics contains no $h$. How can a "classical" partition function legitimately contain $h^{-sN}$? What does its presence tell you about the status of the classical formulation?

**C2.** In the rotor calculation of §6.3 the $2J+1$ degeneracy never appeared, yet the answer matched the quantum high-$T$ result. Where did the degeneracy "go"?

**C3.** The unit-Jacobian property holds for $(q,p)$ but not $(q,\dot q)$. Using $p_\phi = I\sin^2\theta\,\dot\phi$, show concretely what would go wrong in §6.3 if you integrated over $\dot\phi$ instead of $p_\phi$.

**C4.** Both $N!$ and $\sigma$ correct for indistinguishability. State precisely what is permuted in each case, and why a crystal needs neither.

**C5.** "Is nitrogen classical at 300 K?" — explain why this question is ill-posed, and give the properly-posed version.

**C6.** Why is $\Theta_{vib}$ unambiguous while $\Theta_r$ requires a convention? Trace it to the shape of the two ladders.

**C7.** $\Theta_{tr}$ depends on container size $L$, but $\Theta_r$ and $\Theta_{vib}$ do not. Explain the asymmetry, and say what happens to $\Theta_{tr}$ in a 1 nm pore.

**C8.** Vibration has no degeneracy while rotation has $2J+1$. What is different about the two motions that produces this?

**C9.** MD gives correct radial distribution functions for a system whose vibrations are not classical. Why doesn't the vibrational failure contaminate the RDF, while it does contaminate the free energy?

**C10.** Equipartition gives $\tfrac12k_BT$ per quadratic term with no dependence on $k_s$ or $I$. Where did those constants go, and why is their disappearance a signature of the classical limit specifically?

## Numerical

**N1.** Compute $q_{vib} = k_BT/h\nu$ for a Cr–Cl stretch at $\tilde\nu = 400$ cm⁻¹ ($h\nu = 7.95\times10^{-21}$ J) at (a) 300 K, (b) 900 K, (c) 3000 K. Compare each with the exact $1/(1-e^{-\beta h\nu})$ and state whether the classical treatment is acceptable.

**N2.** Carry out the phase-space integral for a **2-D** harmonic oscillator, $H = \dfrac{p_x^2+p_y^2}{2\mu}+\dfrac{k_s(x^2+y^2)}{2}$. Show $q = (k_BT/h\nu)^2$ and explain why the exponent equals the number of degrees of freedom.

**N3.** A nonlinear molecule has $s = 6$. Write $d\mathbf{p}^{6N}$ and $d\mathbf{q}^{6N}$ explicitly for one molecule, naming each coordinate, and state the power of $h$ for $N$ such molecules.

**N4.** For N₂ at 300 K ($I = 1.40\times10^{-46}$ kg m², $\sigma = 2$), evaluate $q_{rot} = 8\pi^2Ik_BT/(\sigma h^2)$ and confirm it equals $T/(\sigma\Theta_r)$ with $\Theta_r = 2.87$ K.

**N5.** Compute $\Theta_{vib}$ and classify each as classical / borderline / frozen at 300 K and 900 K:
(a) I₂, 214 cm⁻¹  (b) Cl₂, 560 cm⁻¹  (c) HCl, 2991 cm⁻¹  (d) H₂, 4401 cm⁻¹

**N6.** For CO ($m_C = 12.00$ u, $m_O = 16.00$ u, $l = 1.128$ Å):
(a) Compute $\mu$, then $I$, then $\Theta_r$.
(b) Convert to the rotational constant $B$ in cm⁻¹ and check against the literature value 1.931 cm⁻¹.
(c) At what temperature is $T/\Theta_r = 10$?

**N7.** H₂ and I₂ are both homonuclear diatomics, yet $\Theta_r(\text{H}_2) = 85.4$ K while $\Theta_r(\text{I}_2) = 0.054$ K — a factor of 1600. Using $\Theta_r \propto 1/\mu l^2$, account for that ratio from the masses and bond lengths ($l_{\text{H}_2} = 0.741$ Å, $l_{\text{I}_2} = 2.666$ Å).

**N8.** A CrCl₃ cluster's Hessian gives modes at 95, 118, 118, 385, 465, 465 cm⁻¹. Compute $\Theta_{vib}$ for each and state which are classical at 900 K. For the others, estimate the error of a classical treatment using $q_{cl}/q_{QM} = x/(1-e^{-x})$ with $x = \Theta_{vib}/T$.

**N9.** Using equipartition, predict $C_V/R$ for CO₂ (linear, 3 atoms) at a temperature where *everything* is active. Count translational, rotational and vibrational contributions separately ($3n-5$ vibrational modes for a linear molecule). Then explain why the measured value at 300 K is only about 3.5.

---

## Constants and conversions

| Symbol / quantity | Value |
|---|---|
| $k_B$ | $1.381\times10^{-23}$ J/K $= 8.617\times10^{-5}$ eV/K |
| $h$ | $6.626\times10^{-34}$ J·s |
| $\hbar$ | $1.055\times10^{-34}$ J·s |
| $c$ | $2.998\times10^{10}$ cm/s |
| $N_A$ | $6.022\times10^{23}$ mol⁻¹ |
| $R$ | $8.314$ J mol⁻¹ K⁻¹ |
| 1 u | $1.661\times10^{-27}$ kg |
| $k_BT$ at 300 K | $4.14\times10^{-21}$ J $= 0.02585$ eV |
| $hc/k_B$ | $1.4388$ cm·K → $\Theta\,[\text{K}] = 1.4388\,\tilde\nu\,[\text{cm}^{-1}]$ |
| 1 eV | $\leftrightarrow 11{,}600$ K |
| 1 cm⁻¹ | $1.986\times10^{-23}$ J |
