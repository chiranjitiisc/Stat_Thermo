# Topic 1 — Classical Mechanics for Statistical Thermodynamics

**Lagrangian and Hamiltonian forms, phase space, conservation laws and Liouville's theorem — built from scratch**

*CH236 Statistical Thermodynamics · Topic 1 of the course*

*Contents*

0. [Why a stat-thermo course starts with classical mechanics](#0)
1. [What classical mechanics is trying to do: the state](#1)
2. [Generalized coordinates and degrees of freedom](#2)
3. [The Lagrangian and the Euler–Lagrange equation](#3)
4. [Generalized momentum](#4)
5. [The Hamiltonian and Hamilton's equations](#5)
6. [Phase space](#6)
7. [Conservation laws](#7)
8. [Liouville's theorem](#8)
9. [Phase-space volume in any coordinates, and where $h$ comes in](#9)
10. [Summary, common slips, and practice problems](#10)

**Notation used** (every symbol is defined again where it first appears)

| Symbol | Meaning |
|---|---|
| $t$ | time (s) |
| $x,\ v$ | position (m), velocity (m/s) |
| $m,\ g$ | mass (kg), gravitational acceleration ($\approx 10$ m/s² in the examples) |
| $q$ | a generalized coordinate (any convenient position-like number: a length, an angle, …) |
| $\dot q$ | "q-dot" $= dq/dt$, the rate of change of $q$; two dots, $\ddot q$, mean the second time derivative |
| $s$ | number of degrees of freedom |
| $K,\ U$ | kinetic energy, potential energy |
| $L = K - U$ | the Lagrangian |
| $p = \partial L/\partial \dot q$ | generalized (conjugate) momentum |
| $H$ | the Hamiltonian (total energy written in terms of $q$ and $p$) |
| $\partial L/\partial \dot q$ | partial derivative: change of $L$ when only $\dot q$ is nudged, everything else held fixed |
| $\gamma$ | friction strength (1/s) |
| $h$ | Planck's constant, $6.626\times10^{-34}$ J·s |
| $\beta$ | $1/(k_B T)$, with $k_B$ Boltzmann's constant and $T$ temperature |

---

<a name="0"></a>

# 0. Why a stat-thermo course starts with classical mechanics

In the Ensembles notes (§1.5) the sum over quantum energy levels is replaced by an integral over **every particle's position and momentum**:

$$Q_{NVT} = \frac{1}{N!\,h^{3N}}\int e^{-\beta H(\mathbf p,\mathbf q)}\; d\mathbf p^{3N}\, d\mathbf q^{3N}$$

To understand this one line we need to know:

1. what the "state" $(\mathbf q,\mathbf p)$ of a system is (§1, §2, §4),
2. what $H(\mathbf p,\mathbf q)$ is (§5),
3. what the space of all states looks like (§6),
4. why integrating over $d\mathbf q\,d\mathbf p$ is legitimate — and why momenta, not velocities (§8, §9),
5. where the $h^{3N}$ comes from (§9).

This topic builds each piece, one step at a time.

---

<a name="1"></a>

# 1. What classical mechanics is trying to do: the state

**The goal in one sentence:** if I know what a system looks like *right now*, predict what it looks like at any *later* time. (That is exactly what an MD code does every timestep.)

## 1.1 Example: a ball thrown straight up

- $t$ = time since the throw, $x$ = height above the hand, $v$ = velocity (positive = upward)
- start: $x = 0$, $v = +10$ m/s; gravity gives a constant acceleration $a = -g = -10$ m/s²
- Newton's law $F = ma$ (force = mass × acceleration) with constant $a$ gives

$$v(t) = 10 - 10t, \qquad x(t) = 10t - 5t^2$$

| $t$ (s) | $v = 10-10t$ (m/s) | $x = 10t - 5t^2$ (m) |
|---|---|---|
| 0 | +10 | 0 |
| 0.5 | +5 | 5 − 1.25 = **3.75** |
| 1.0 | 0 | 10 − 5 = 5 (top) |
| 1.5 | −5 | 15 − 11.25 = **3.75** |
| 2.0 | −10 | 20 − 20 = 0 |

![Ball trajectory: same position at t = 0.5 s and t = 1.5 s, opposite velocities](figures/fig01_ball_state.png)

## 1.2 The key idea

At $t = 0.5$ s and $t = 1.5$ s the ball is at the **same height** (3.75 m) but moving in **opposite directions**. Position alone does not fix the future; position **and** velocity do.

> **State of a particle = its position + its velocity** (later: position + momentum, $p = mv$).
> State now + the force rule → the whole future. That is the entire job of classical mechanics.

**Counting:** one atom in 3D needs $(x, y, z, v_x, v_y, v_z)$ = **6 numbers**; $N$ atoms need **$6N$**. (Velocity and momentum carry the *same* information — you don't count both.)

The Lagrangian and Hamiltonian forms are **not new physics**. They are two smarter ways of writing the same rule $F = ma$, which pay off when coordinates become awkward (angles, rigid bonds, rotating molecules).

---

<a name="2"></a>

# 2. Generalized coordinates and degrees of freedom

## 2.1 Why Newton gets clumsy

$F = ma$ is written in Cartesian coordinates $(x, y, z)$. Real systems often have parts that are **forced** to move in a fixed way — a rod keeps its length, a bond is rigid, a bead cannot leave its wire. Such a restriction is a **constraint**, and in Cartesian coordinates constraints are messy.

## 2.2 Example: a pendulum

A bob of mass $m$ hangs on a rigid rod of length $\ell$ and swings in a plane.

![Pendulum: x and y are tied together by the rod; one angle theta is enough](figures/fig02_pendulum.png)

**Way 1 — Cartesian $(x, y)$.** $x$ = horizontal distance from the pivot, $y$ = depth below it. They are *not* free: the rod forces $x^2 + y^2 = \ell^2$. Writing $F = ma$ for $x$ and $y$ brings in the rod tension $T$, which is unknown and changes during the swing.

**Way 2 — one angle $\theta$** (rod angle from vertical). With $\ell = 1$ m, $\theta = 30°$:

- $x = \ell\sin\theta = 1\times0.5 = 0.5$ m
- $y = \ell\cos\theta = 1\times0.866 = 0.866$ m
- check: $0.5^2 + 0.866^2 = 0.25 + 0.75 = 1.00 = \ell^2$ ✓

One number gives both, the constraint is satisfied **automatically**, and $T$ never appears.

## 2.3 Definitions

- **Generalized coordinates** $q_1, q_2, \dots$: any set of numbers that pins down where everything is, chosen to suit the problem. They need not be lengths (angles are fine).
- **$\dot q$** = $dq/dt$. For the pendulum $q = \theta$ and $\dot q = \dot\theta$ (rad/s).
- **Degrees of freedom:**

$$s = (\text{number of Cartesian coordinates}) - (\text{number of constraints})$$

- A **constraint** is something *not allowed to change* (subtract it). A **degree of freedom** is something *free to change* (it *is* a coordinate).

| System | Cartesian | Constraints | $s$ |
|---|---|---|---|
| Pendulum | 2 | 1 (rod length) | 1: $\theta$ |
| Argon atom | 3 | 0 | 3: $x, y, z$ |
| Rigid N₂ | 2 × 3 = 6 | 1 (bond length) | **5**: centre of mass $X, Y, Z$ + 2 angles $\theta, \phi$ |
| Vibrating N₂ | 6 | 0 | 6: $X, Y, Z, \theta, \phi$ + bond length $r$ |
| Rigid H₂O | 3 × 3 = 9 | 3 (two O–H lengths + H–O–H angle) | **6**: 3 translation + 3 rotation |

The rigid-N₂ row is exactly the $s = 5$ used in the Ensembles notes for homonuclear diatomics. The full **state** needs $2s$ numbers ($s$ coordinates + $s$ rates).

![Counting degrees of freedom of a rigid water molecule](figures/fig03_water_dof.png)

**Why N₂ has 5 but water has 6:** both N₂ atoms sit *on* the bond axis, so spinning N₂ about that axis moves no atom — it is not a real coordinate. Water is bent, so every spin moves the H atoms.

**Still missing:** $F = ma$ tells us how $x, y, z$ change, not how $\theta$ changes. We need a recipe that works **directly in any $q$** → the Lagrangian.

---

<a name="3"></a>

# 3. The Lagrangian and the Euler–Lagrange equation

## 3.1 Ingredients and recipe

- $K$ = kinetic energy (depends on the velocities $\dot q$)
- $U$ = potential energy (depends on the coordinates $q$)
- **Lagrangian:** $L = K - U$ (minus, not plus)

**Euler–Lagrange equation** (one for each coordinate $q$):

$$\frac{d}{dt}\left(\frac{\partial L}{\partial \dot q}\right) - \frac{\partial L}{\partial q} = 0$$

$\partial L/\partial\dot q$ means: change $\dot q$ alone, holding $q$ fixed. Inside $L$, **$q$ and $\dot q$ are treated as two separate variables** — that is the one strange rule.

![What each piece of the Euler–Lagrange recipe picks out](figures/fig04_lagrangian_recipe.png)

## 3.2 Test on the ball

$q = x$: $K = \tfrac12 m\dot x^2$, $U = mgx$, so $L = \tfrac12 m\dot x^2 - mgx$.

1. $\partial L/\partial\dot x = m\dot x$ → mass × velocity = **momentum** ✓
2. $\frac{d}{dt}(m\dot x) = m\ddot x$
3. $\partial L/\partial x = -mg$ → the **force** of gravity ✓
4. Recipe: $m\ddot x - (-mg) = 0 \Rightarrow \ddot x = -g = -10$ m/s² — the same as §1 ✓

**Numbers ($m = 0.2$ kg):** momentum at $t = 0.5$ s is $0.2\times5 = +1$ kg·m/s, at $t = 1.5$ s it is $0.2\times(-5) = -1$. It fell by 2 in 1 s, and the force is $-mg = -2$ N. Rate of change of momentum = force ✓

**Why $K - U$?** $K$ holds the velocities, so $\partial/\partial\dot q$ pulls out the momentum; $U$ holds the positions, so $\partial/\partial q$ pulls out the force (the minus sign makes force $= -$ slope of $U$). The deeper reason is the principle of least action — not needed to *use* $L$.

## 3.3 The payoff: the pendulum, with no tension

$q = \theta$. The bob moves on an arc of length $\ell\theta$, so its speed is $\ell\dot\theta$; it sits $\ell\cos\theta$ *below* the pivot (pivot = zero height).

$$K = \tfrac12 m\ell^2\dot\theta^2,\qquad U = -mg\ell\cos\theta,\qquad L = \tfrac12 m\ell^2\dot\theta^2 + mg\ell\cos\theta$$

1. $\partial L/\partial\dot\theta = m\ell^2\dot\theta$, and its time derivative is $m\ell^2\ddot\theta$
2. $\partial L/\partial\theta = -mg\ell\sin\theta$
3. $m\ell^2\ddot\theta + mg\ell\sin\theta = 0$, so

$$\boxed{\ddot\theta = -\frac{g}{\ell}\sin\theta}$$

**The tension $T$ never appears.** $\ddot\theta$ is an *angular* acceleration (rad/s²); the bob's acceleration along its arc is $\ell\ddot\theta = -g\sin\theta$. At $\theta = 30°$, $\ell = 1$ m: $\ddot\theta = -10\times0.5 = -5$ rad/s².

---

<a name="4"></a>

# 4. Generalized momentum

Each coordinate gets its own partner momentum (the momentum **conjugate** to $q$):

$$p = \frac{\partial L}{\partial \dot q}$$

| Coordinate $q$ | $p = \partial L/\partial\dot q$ | Units | What it is |
|---|---|---|---|
| ball: $x$ | $m\dot x$ | kg·m/s | ordinary momentum |
| pendulum: $\theta$ | $m\ell^2\dot\theta$ | kg·m²/s | **angular** momentum |
| plane, polar: $r$ | $m\dot r$ | kg·m/s | momentum along the radius |
| plane, polar: $\phi$ | $m r^2\dot\phi$ | kg·m²/s | **angular** momentum |

(For the polar rows: $r$ = distance from the origin, $\phi$ = angle around it, $K = \tfrac12 m(\dot r^2 + r^2\dot\phi^2)$.)

So **$p$ is not always mass × velocity** — its units follow the units of $q$.

**Numbers:** $m = 0.2$ kg, $\ell = 2$ m, $\dot\theta = 1$ rad/s. Bob speed $= \ell\dot\theta = 2$ m/s, ordinary momentum $= 0.4$ kg·m/s. $p_\theta = m\ell^2\dot\theta = 0.2\times4\times1 = 0.8$ kg·m²/s $= \ell\times(mv) = 2\times0.4$ ✓ — the angular momentum about the pivot.

**Rigid N₂:** five coordinates $X, Y, Z, \theta, \phi$ pair with $p_X, p_Y, p_Z, p_\theta, p_\phi$ → $2s = 10$ numbers per molecule. These are exactly the $dp_X\,dp_Y\,dp_Z\,dp_\theta\,dp_\phi$ in the Ensembles notes' phase-space element, and the notes' $p_{x_i} = m\dot x_i$ is the Cartesian case of $p = \partial L/\partial\dot q$.

---

<a name="5"></a>

# 5. The Hamiltonian and Hamilton's equations

## 5.1 Definition

$$H = \sum_i p_i\dot q_i - L \qquad\text{then replace every } \dot q \text{ by its expression in } p$$

The "$p\dot q - L$" step is the bookkeeping that swaps $\dot q$ out and $p$ in. For every system in this course the result is simply **$H = K + U$ written with momenta**.

**Ball** ($p = m\dot x \Rightarrow \dot x = p/m$):

$$H = p\frac{p}{m} - \left[\tfrac12 m\left(\frac{p}{m}\right)^2 - mgx\right] = \frac{p^2}{m} - \frac{p^2}{2m} + mgx = \frac{p^2}{2m} + mgx = K + U\ \checkmark$$

## 5.2 Hamilton's equations

$$\dot q = \frac{\partial H}{\partial p}, \qquad \dot p = -\frac{\partial H}{\partial q}$$

Ball: $\dot x = p/m$ (the definition of momentum) and $\dot p = -mg$ (Newton) ✓

![Hamilton's equations: momentum moves position, position (via the force) moves momentum](figures/fig05_hamilton_loop.png)

Lagrange gives **one second-order** equation per coordinate; Hamilton gives **two first-order** equations per coordinate. Same physics. Velocity Verlet in MD runs exactly this loop: move positions using momenta, update momenta using forces.

## 5.3 Energy stays fixed (ball, $m = 0.2$ kg)

| $t$ (s) | $x$ (m) | $p = mv$ | $p^2/2m$ (J) | $mgx$ (J) | $H$ (J) |
|---|---|---|---|---|---|
| 0 | 0 | 2 | 4/0.4 = 10 | 0 | **10** |
| 0.5 | 3.75 | 1 | 2.5 | 7.5 | **10** |
| 1.0 | 5 | 0 | 0 | 10 | **10** |
| 1.5 | 3.75 | −1 | 2.5 | 7.5 | **10** |

## 5.4 Pendulum in Hamiltonian form

With $\dot\theta = p_\theta/(m\ell^2)$:

$$H = \frac{p_\theta^2}{2m\ell^2} - mg\ell\cos\theta,\qquad \dot\theta = \frac{p_\theta}{m\ell^2},\qquad \dot p_\theta = -mg\ell\sin\theta$$

Differentiating the first and using the second gives back $\ddot\theta = -(g/\ell)\sin\theta$ ✓

For $N$ atoms in Cartesian coordinates, the same procedure gives $H = \sum_i \frac{\mathbf p_i^2}{2m} + U(\mathbf r_1,\dots,\mathbf r_N)$ — eq. 1.77 of the Ensembles notes, the $H$ inside the partition function.

---

<a name="6"></a>

# 6. Phase space

**Phase space** = a space whose axes are all the $q$'s and all the $p$'s. The state at one instant is **one point**; as time runs, Hamilton's equations move it along a **trajectory**.

## 6.1 Example: mass on a spring

$x$ = stretch, $k$ = spring stiffness (force per metre; the spring pulls back with $-kx$, so $U = \tfrac12 kx^2$). With $m = 1$ kg, $k = 4$ N/m:

$$H = \frac{p^2}{2m} + \frac12 kx^2 = \frac{p^2}{2} + 2x^2$$

At $H = 2$ J every visited state satisfies $p^2/2 + 2x^2 = 2$:

- $p = 0$: $x = \pm1$ m (turning points)
- $x = 0$: $p = \pm2$ kg·m/s (fastest point)

→ an **ellipse**, travelled clockwise (when $p > 0$, $x$ increases).

![Phase space of the spring: energy ellipses, and two states with the same x](figures/fig06_spring_phase_space.png)

## 6.2 What the picture says

- **One loop = one oscillation.** $K$ and $U$ swap; $H$ stays the same.
- **Energy picks the ellipse.** Extents: $x_{\max} = \sqrt{2H/k}$, $p_{\max} = \sqrt{2mH}$ — both $\propto\sqrt H$. Doubling $H$ (2 → 4 J) grows each by $\sqrt2$ (1 → 1.41 m, 2 → 2.83 kg·m/s); multiplying $H$ by 9 grows each by 3. The **enclosed area** $= \pi x_{\max}p_{\max} = 2\pi H\sqrt{m/k}$ grows in proportion to $H$ ($2\pi \to 4\pi$).
- **§1 again:** at $x = 0.5$ m, $p^2/2 = 2 - 2(0.5)^2 = 1.5$, so $p = \pm1.73$ — same position, opposite momenta.
- **Trajectories never cross.** A point *is* the full state, and the state fixes the future uniquely. If two trajectories met, they would share a state and therefore be the same trajectory.

## 6.3 Scaling up

For $N$ atoms in 3D, phase space has **$6N$ axes**, and **the whole system is one point**. An MD run traces that one point's trajectory. An **ensemble** is a cloud of such points, one per copy of the system. Postulate 1 of the Ensembles notes says an isolated system visits every point on its fixed-energy surface (here: the ellipse) with equal frequency.

---

<a name="7"></a>

# 7. Conservation laws

## 7.1 Rule 1 — a missing coordinate gives a conserved momentum

If a coordinate $q$ does **not appear** in $L$ (only $\dot q$ does), then $\partial L/\partial q = 0$, the Euler–Lagrange equation becomes $\frac{d}{dt}(\partial L/\partial\dot q) = 0$, and

$$p = \frac{\partial L}{\partial\dot q} = \text{constant}$$

(In Hamilton's language: $\dot p = -\partial H/\partial q = 0$.) Such a $q$ is called **cyclic**.

- Free particle: $L = \tfrac12 m\dot x^2$ has no $x$ → $p = m\dot x$ conserved (momentum conservation).
- Central force: $L = \tfrac12 m(\dot r^2 + r^2\dot\phi^2) - U(r)$ has no $\phi$ → $p_\phi = mr^2\dot\phi$ conserved (angular momentum).

**Numbers ($m = 1$ kg):** at A, $r = 2$ m and $\dot\phi = 1$ rad/s → $p_\phi = 4$. At B, $r = 1$ m → $1\times1\times\dot\phi = 4$, so $\dot\phi = 4$ rad/s. Closer means faster — like an ice skater pulling in their arms.

![Angular momentum conservation: closer to the centre means faster turning](figures/fig12_angular_momentum.png)

## 7.2 Rule 2 — no explicit time in $H$ gives conserved energy

$H$ changes only because $q$ and $p$ change (chain rule), then substitute Hamilton's equations:

$$\frac{dH}{dt} = \frac{\partial H}{\partial q}\dot q + \frac{\partial H}{\partial p}\dot p = \frac{\partial H}{\partial q}\frac{\partial H}{\partial p} - \frac{\partial H}{\partial p}\frac{\partial H}{\partial q} = 0$$

The terms cancel exactly — provided nothing in $H$ depends on the clock directly.

## 7.3 The pattern: symmetry ↔ conservation (Noether's theorem)

| If nothing changes when you… | …this is conserved |
|---|---|
| **shift** the system in space (no $x$ in $L$) | linear momentum |
| **rotate** it (no $\phi$ in $L$) | angular momentum |
| **wait** (no $t$ in $H$) | energy |

## 7.4 Why stat thermo (and MD) cares

- An isolated system conserves energy → it lives on its fixed-$H$ surface → the NVE (microcanonical) starting point.
- In MD, total momentum is conserved, so temperature is computed with **$3N - 3$** degrees of freedom (LAMMPS subtracts 3 by default; change with `compute_modify extra/dof`).
- A box periodic in $x, y$ with a flat wall whose potential depends only on $z$: shifting in $x$ or $y$ changes nothing → $p_x, p_y$ conserved; shifting in $z$ changes the distance to the wall → $p_z$ **not** conserved. Energy is conserved in NVE (the wall does not change with time). Strictly, only 2 momentum components are then locked.
- A thermostat (NVT) deliberately breaks energy conservation.

---

<a name="8"></a>

# 8. Liouville's theorem

## 8.1 What is moving: copies, not atoms

**One system = one point.** A point has zero area, so there is nothing to conserve. Liouville's theorem is about a **group of copies** of the system (an ensemble), each started slightly differently, each following Hamilton's equations **on its own** (the copies never touch).

> For an $N$-atom MD box, one run is **one point** in $6N$-dimensional phase space. A "copy" is a whole second box with all $N$ atoms. The atoms are **coordinates of the point**, not separate points.

![One run is one point; an ensemble of boxes is a cloud](figures/fig11_one_system_vs_ensemble.png)

**Liouville's theorem:** follow any group of copies. The phase-space area (volume, in many dimensions) they occupy **never changes**. The cloud flows like an **incompressible fluid**: it can bend, stretch and tilt, but not compress or spread.

## 8.2 The spring ensemble

64 identical springs ($m = 1$ kg, $k = 4$ N/m) started with $x \in [0.8, 1.2]$ m and $p \in [-0.2, 0.2]$ kg·m/s:

- copies inside the patch: 64 (none can leave or enter — the edge is itself made of trajectories, and trajectories never cross)
- area = $0.4\times0.4 = 0.16$ J·s
- crowding = $64/0.16 = 400$ copies per unit area

Solving Hamilton's equations, after a quarter period ($t = \pi/4 \approx 0.785$ s) each copy moves to $x = p_0/2$, $p = -2x_0$. The patch becomes $0.2$ wide and $0.8$ tall: area $= 0.16$ ✓.

![The spring ensemble at several times: the patch moves and tilts, its area stays 0.160](figures/fig07_liouville_spring_snapshots.png)

**It can look smaller — count instead.** Thin and tilted shapes look smaller than they are (a 1 cm × 16 cm strip and a 4 cm × 4 cm square both cover 16 cm²). Cut the patch into cells of $0.1\ \text{m}\times0.1\ \text{kg·m/s} = 0.01$ J·s:

![Cell count: 4 × 4 = 16 cells at the start, 2 × 8 = 16 cells after a quarter turn](figures/fig08_cell_count.png)

Width halved → height doubled. Any squeeze in one direction is matched by an equal stretch in the other.

## 8.3 A messier flow: the pendulum

In the spring, every copy takes the same time per lap, so the patch stays compact. In a pendulum, **bigger swings take longer** (near the top, gravity's pull back along the arc is weak). With $m = 1$ kg, $\ell = 1$ m, $g = 10$ m/s² ($H = p_\theta^2/2 - 10\cos\theta$), 100 copies start in $\theta \in [1.4, 2.0]$ rad, $p_\theta \in [-0.5, 0.5]$ (area 0.60):

| Copy | Energy $H$ | Biggest swing | Time per lap | Laps in 10 s |
|---|---|---|---|---|
| inner edge | −1.70 J | 80° | 2.26 s | 4.4 |
| outer edge | +4.29 J | 115° | 2.65 s | 3.8 |

The outer side falls behind the inner side, so the patch is dragged into a long thin curl — **but its area stays 0.60**.

![Pendulum ensemble: the patch stretches into a curl while its area stays 0.60](figures/fig09_liouville_pendulum.png)

**Analogy:** a drop of ink in slowly stirred water is stretched into a long streak, but its volume cannot change, because water is incompressible. **Liouville preserves the amount of phase space, not the shape.**

## 8.4 Why the area cannot change

Zoom in on a tiny rectangle of copies: width $\Delta q$, height $\Delta p$, area $\Delta q\,\Delta p$. Each edge moves at its own speed.

- If the right edge moves sideways faster than the left, the width grows: (width growth rate)/width $= \partial\dot q/\partial q$.
- If the top edge moves down faster than the bottom, the height shrinks: (height growth rate)/height $= \partial\dot p/\partial p$.

$$\frac{1}{\text{area}}\frac{d(\text{area})}{dt} = \frac{\partial\dot q}{\partial q} + \frac{\partial\dot p}{\partial p}$$

Substitute Hamilton's equations ($\dot q = \partial H/\partial p$, $\dot p = -\partial H/\partial q$):

$$\frac{\partial\dot q}{\partial q} + \frac{\partial\dot p}{\partial p} = \frac{\partial^2H}{\partial q\,\partial p} - \frac{\partial^2H}{\partial p\,\partial q} = 0$$

The order of partial derivatives doesn't matter, so the terms cancel. **The minus sign in Hamilton's second equation is the whole reason.**

**Tilting is free:** if the top of the patch slides sideways relative to the bottom, the rectangle becomes a parallelogram with the same base and height — like pushing a deck of cards. Tilting never changes area; only stretching and squeezing do.

**Spring check:** $\dot x = p$ depends only on $p$ → $\partial\dot x/\partial x = 0$; $\dot p = -4x$ depends only on $x$ → $\partial\dot p/\partial p = 0$. The spring's flow is pure deck-of-cards tilting.

## 8.5 What breaks it: friction

Add a friction force opposing motion: $\dot p = -4x - \gamma p$ ($\gamma$ = friction strength, 1/s). Now $\partial\dot p/\partial p = -\gamma$, so

$$\text{Area}(t) = \text{Area}(0)\,e^{-\gamma t}$$

With $\gamma = 0.5$ s⁻¹: 0.16 → **0.097** (1 s) → **0.059** (2 s) → **0.022** (4 s). The area halves every $\ln 2/\gamma = 1.39$ s.

![With friction the patch spirals in and its area decays exponentially](figures/fig10_friction.png)

Every copy ends at $(x, p) = (0, 0)$ — copies that started differently become indistinguishable. Friction leaks energy to the surroundings, so **no Hamiltonian exists** for this motion and the cancellation in §8.4 fails.

**Link to MD:** a Langevin thermostat adds exactly this kind of friction (shrinks the cloud) plus random kicks (spread it out); the balance is the $e^{-\beta H}$ distribution.

## 8.6 Why stat thermo cares

Put together: (1) every copy stays on its own energy surface (§7), and (2) patches keep their volume (Liouville). Then **any density of copies that depends only on $H$**, e.g. $\rho = e^{-\beta H}$, looks the same at every moment — it is **stationary**, which is what **equilibrium** means. This is why $e^{-\beta H(\mathbf q,\mathbf p)}$ is a valid classical equilibrium distribution, and why spreading copies evenly over a fixed-energy surface (equal a priori probabilities) stays even.

A density that depends on something else, e.g. $\rho = e^{-\beta x^2}$, is **not** stationary: copies move between different $x$ values, so the pattern travels around the ellipse.

---

<a name="9"></a>

# 9. Phase-space volume in any coordinates, and where $h$ comes in

## 9.1 The requirement

The partition function adds up phase-space volume. If switching from Cartesian to polar coordinates changed that volume, the number of states would change — physically meaningless. The Ensembles notes state the requirement: *"the Jacobian of transformation between co-ordinate transformations is unity."*

## 9.2 Check: one particle in a plane

Cartesian $(x, y, p_x, p_y)$ vs polar $(r, \phi, p_r, p_\phi)$, with $p_r = m\dot r$, $p_\phi = mr^2\dot\phi$.

**Positions.** A tiny polar box has a radial side $dr$ and a sideways arc $r\,d\phi$:

$$dx\,dy = r\,dr\,d\phi \qquad\text{(grows with } r\text{)}$$

**Momenta**, at a fixed position. Split the momentum into a radial part $p_r$ and a sideways part $p_{\text{side}}$ — a rotation, which keeps areas. Since $p_\phi = mr^2\dot\phi = r\times(mr\dot\phi) = r\,p_{\text{side}}$, we have $p_{\text{side}} = p_\phi/r$:

$$dp_x\,dp_y = \frac{dp_r\,dp_\phi}{r} \qquad\text{(shrinks with } r\text{)}$$

**Product:**

$$dx\,dy\,dp_x\,dp_y = (r\,dr\,d\phi)\left(\frac{dp_r\,dp_\phi}{r}\right) = dr\,d\phi\,dp_r\,dp_\phi \quad\Rightarrow\quad \text{Jacobian} = 1\ \checkmark$$

![Same polar box: twice the area in position at r = 2, half the area in momentum](figures/fig13_jacobian_polar.png)

**Numbers** at $r = 2$ m with $dr = d\phi = dp_r = dp_\phi = 0.01$: polar volume $= 10^{-8}$; Cartesian position area $= 2\times10^{-4}$, momentum area $= 0.5\times10^{-4}$, product $= 10^{-8}$ ✓

## 9.3 Why momenta, not velocities

Because $p_\phi = mr^2\dot\phi$, a box in $(r, \phi, \dot r, \dot\phi)$ is smaller than the matching box in $(r, \phi, p_r, p_\phi)$ by a factor $m^2r^2$. The $m^2$ is a harmless constant, but the $r^2$ would weight states far from the origin differently from states near it. **With $p$, the stretch in position and the squeeze in momentum always cancel** — the same balance as in Liouville's theorem.

## 9.4 Where $h$ comes in

Phase-space volume has units of **J·s per $(q, p)$ pair** (e.g. m × kg·m/s). A partition function must be a pure number — a count of states. Quantum mechanics says each state occupies a phase-space volume of about $h = 6.626\times10^{-34}$ J·s per pair:

$$\text{number of states} \approx \frac{\text{phase-space volume}}{h^{\,(\text{number of pairs})}}$$

This is the $1/h^3$ of eq. 1.80 (giving $q_{\text{class}} = V/\Lambda^3$) and the $h^{3N}$ of eq. 1.82. The extra $1/N!$ (swapping identical atoms gives no new state) belongs to the ensembles topic.

**Scale:** the spring patch of area 0.16 J·s holds $0.16/6.626\times10^{-34} \approx 2.4\times10^{32}$ states — so many that treating phase space as a smooth continuum is an excellent approximation.

---

<a name="10"></a>

# 10. Summary, common slips, and practice problems

## 10.1 The chain of results

1. **State** = positions + momenta; it fixes the whole future.
2. **Generalized coordinates** $q$: any convenient set; $s$ = Cartesian coordinates − constraints.
3. **Lagrangian** $L = K - U$; Euler–Lagrange gives the motion in any $q$, with no constraint forces.
4. **Generalized momentum** $p = \partial L/\partial\dot q$ — not always $mv$.
5. **Hamiltonian** $H = p\dot q - L = K + U$ in terms of $p$; $\dot q = \partial H/\partial p$, $\dot p = -\partial H/\partial q$.
6. **Phase space:** one point = one whole system; trajectories never cross.
7. **Conservation:** missing coordinate → conserved $p$; no explicit $t$ → conserved $H$; symmetry ↔ conservation.
8. **Liouville:** a cloud of copies keeps its phase-space volume (Hamilton's minus sign); friction breaks it; densities that depend only on $H$ are stationary.
9. **$d\mathbf q\,d\mathbf p$** is the same in every coordinate system; dividing by $h$ per pair turns volume into a count of states → the classical partition function.

## 10.2 Common slips

| Slip | Correct idea |
|---|---|
| "State = 3 velocities + 3 momenta" | Velocity and momentum carry the same information. State = **3 positions + 3 momenta** (or velocities). |
| Treating the centre of mass as a constraint | A constraint is something *fixed*. The centre of mass is *free* — it is a degree of freedom. |
| Counting one O–H bond in water | Water has **two** O–H bonds, each a constraint, plus the angle → 3 constraints. |
| "Double the energy → double the ellipse" | Energy goes as the **square** of $x$ and $p$: extents scale as $\sqrt{\text{energy factor}}$ ($\times2 \to \sqrt2$, $\times9 \to 3$). The *area* scales with the energy. |
| "Liouville: each system keeps its area" | One system is one point (zero area). Liouville is about a **group of copies of the whole system**. |
| "The atoms in my MD box are the copies" | The whole box is **one point** in $6N$-D. A copy is a whole second box. |
| "The patch looks smaller, so the area shrank" | Thin or tilted shapes look smaller. **Count cells** — the area is unchanged. |

## 10.3 Practice problems

Try each before opening the answer.

**P1.** How many numbers specify the state of one argon atom in 3D? Of $N$ atoms?

<details>
<summary>Answer</summary>

6 (3 positions + 3 momenta, or velocities) and $6N$.

</details>

**P2.** A rigid water molecule (both O–H lengths and the H–O–H angle fixed): find $s$.

<details>
<summary>Answer</summary>

$9 - 3 = 6$: centre of mass $X, Y, Z$ (free) + 3 orientation angles (tilt, turn, spin).

</details>

**P3.** N₂ with a vibrating bond: find $s$ and name the coordinates.

<details>
<summary>Answer</summary>

$6 - 0 = 6$: $X, Y, Z$, two bond-direction angles $\theta, \phi$, and the bond length $r$. The same quantity ($r$) is a constraint when fixed and a coordinate when free.

</details>

**P4.** Pendulum: $K = \tfrac12 m\ell^2\dot\theta^2$, $U = -mg\ell\cos\theta$. Find the equation of motion. Does the tension appear?

<details>
<summary>Answer</summary>

$L = \tfrac12 m\ell^2\dot\theta^2 + mg\ell\cos\theta$; $\partial L/\partial\dot\theta = m\ell^2\dot\theta$; $\partial L/\partial\theta = -mg\ell\sin\theta$ → $\ddot\theta = -(g/\ell)\sin\theta$. No tension anywhere.

</details>

**P5.** Particle in a plane, polar coordinates: $K = \tfrac12 m(\dot r^2 + r^2\dot\phi^2)$, $U = U(r)$. Find $p_r$, $p_\phi$ and their units. Which is an angular momentum?

<details>
<summary>Answer</summary>

$p_r = m\dot r$ (kg·m/s); $p_\phi = mr^2\dot\phi$ (kg·m²/s) — the angular momentum, $r\times$(mass × sideways speed $r\dot\phi$).

</details>

**P6.** Build the pendulum Hamiltonian and get Hamilton's equations.

<details>
<summary>Answer</summary>

$H = \dfrac{p_\theta^2}{2m\ell^2} - mg\ell\cos\theta$; $\dot\theta = p_\theta/(m\ell^2)$; $\dot p_\theta = -mg\ell\sin\theta$. Together: $\ddot\theta = -(g/\ell)\sin\theta$.

</details>

**P7.** Spring ($m = 1$ kg, $k = 4$ N/m). If the energy is multiplied by 2, then by 9, by what factor do the $x$-extent and $p$-extent of the ellipse grow?

<details>
<summary>Answer</summary>

$\sqrt2 \approx 1.41$ and $\sqrt9 = 3$ (both extents $\propto\sqrt H$). Check at 18 J: $x^2 = 2\times18/4 = 9 \Rightarrow x = 3$ m; $p^2 = 2\times18 = 36 \Rightarrow p = 6$.

</details>

**P8.** Can two phase-space trajectories with different energies cross?

<details>
<summary>Answer</summary>

No. Each point has exactly one value of $H$; more generally, a point is a full state with a unique future, so trajectories that met would be identical.

</details>

**P9.** MD box periodic in $x, y$, flat attractive wall at the bottom (potential depends on $z$ only), NVE. Which momentum components are conserved? Is energy conserved?

<details>
<summary>Answer</summary>

$p_x, p_y$ conserved (shifting in $x, y$ changes nothing); $p_z$ not (the wall pushes and pulls in $z$). Energy is conserved — the wall does not change with time.

</details>

**P10.** One NVE run of 500 argon atoms: how many phase-space points does it follow, and what do you need for a volume that Liouville talks about?

<details>
<summary>Answer</summary>

One point, in a $6\times500 = 3000$-dimensional space. A volume needs many copies of the **whole** 500-atom box, each started slightly differently (an ensemble).

</details>

**P11.** Spring ensemble started with density $\rho = e^{-\beta x^2}$ (depends on $x$ only). Does this density stay unchanged in time?

<details>
<summary>Answer</summary>

No. After a quarter period each copy has $x = p_0/2$, $p = -2x_0$, so the copy now at $(x, p)$ started with $x_0 = -p/2$; the density has become $e^{-\beta p^2/4}$ — a different pattern. Only densities that depend on $H$ alone (which every copy keeps) are stationary.

</details>

**P12.** With friction $\gamma = 0.5$ s⁻¹, how long until the patch area halves?

<details>
<summary>Answer</summary>

$e^{-0.5t} = \tfrac12 \Rightarrow t = \ln2/0.5 = 1.39$ s.

</details>

**P13.** Repeat the polar-box check of §9.2 at $r = 3$ m (all four sides 0.01). Give the Cartesian position area, momentum area, and product.

<details>
<summary>Answer</summary>

Position: $r\,dr\,d\phi = 3\times10^{-4}$. Momentum: $dp_r\,dp_\phi/r = 10^{-4}/3 = 3.33\times10^{-5}$. Product: $10^{-8}$ — identical to the polar volume.

</details>

**P14.** What are the units of the phase-space element $d\mathbf q^{3N}\,d\mathbf p^{3N}$ for $N$ atoms, and what makes the partition function dimensionless?

<details>
<summary>Answer</summary>

Each $(q, p)$ pair contributes m × kg·m/s = J·s, so the element has units $(\text{J·s})^{3N}$. Dividing by $h^{3N}$ (also $(\text{J·s})^{3N}$) makes it a pure number.

</details>

---

*Figures were generated with Python (matplotlib). The patch areas in the Liouville figures (§8) were computed from the simulated patch outlines, not drawn by hand. Next topic: ensembles (NVT, NPT, μVT) and their connection to thermodynamics.*
