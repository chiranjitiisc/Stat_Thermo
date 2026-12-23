# Topic 3 — The Radial Distribution Function g(r)

**What g(r) is, how it is measured in MD, where it comes from in the NVT ensemble, and how energy and pressure follow from it. Every step derived, every symbol defined.**

*CH236 Statistical Thermodynamics · Topic 3 (radial distribution functions). The compressibility equation and the van der Waals equation from g(r) come next (§12).*

*Contents*

0. [What this topic is about, and notation](#0)
1. [The problem g(r) solves](#1)
2. [Counting neighbours in shells: the working definition](#2)
3. [Reading a g(r) curve](#3)
4. [Counting nearest neighbours: the coordination number](#4)
5. [Where g(r) comes from: the derivation from the NVT ensemble](#5)
6. [A case solvable by hand: the dilute gas, g = e^(−βu)](#6)
7. [The potential of mean force w(r)](#7)
8. [The energy of a liquid from g(r)](#8)
9. [The pressure of a liquid from g(r)](#9)
10. [Summary: the chain, master formulas, common slips](#10)
11. [Practice problems with answers](#11)
12. [What comes next](#12)

---

<a name="0"></a>

# 0. What this topic is about, and notation

**The problem.** A solid is easy to describe: give the lattice. An ideal gas is easy too: every particle is anywhere, independently. A **liquid** is the hard case. It has no lattice and its atoms never stop moving, yet it is not random either, because atoms cannot overlap and they attract their neighbours. We need one number-per-distance that captures this structure. That is g(r).

**The plan of this file:**

1. Say what g(r) means and why we need it (§1).
2. Define it by **counting** neighbours in shells, exactly as an MD code does (§2).
3. Learn to **read** a g(r) and to count nearest neighbours from it (§3–§4).
4. **Derive** g(r) from the NVT ensemble of Topic 2 (§5).
5. Solve it by hand for a **dilute gas**, and generalise with the **potential of mean force** (§6–§7).
6. Get the **energy** and the **pressure** of a liquid from g(r) (§8–§9).

**Notation** (every symbol is defined again where it first appears)

| Symbol | Meaning |
|---|---|
| $N,\ V,\ T$ | number of particles, volume, temperature |
| $\rho = N/V$ | average number density (particles per volume) |
| $\mathbf r_i,\ \mathbf p_i,\ m$ | position, momentum, mass of particle $i$ |
| $\mathbf r^N,\ d\mathbf r^N$ | shorthand for $(\mathbf r_1,\dots,\mathbf r_N)$ and $d\mathbf r_1\cdots d\mathbf r_N$ |
| $r_{ij} = \lvert\mathbf r_j-\mathbf r_i\rvert$ | distance between particles $i$ and $j$ |
| $r$ | a distance measured from the centre of a chosen particle |
| $\Delta r$ | thickness of a spherical shell (the bin width) |
| $V_{\text{shell}}(r)$ | volume of the shell from $r$ to $r+\Delta r$ |
| $n(r)$ | average number of other particles in that shell |
| $g(r)$ | radial distribution function: actual ÷ random |
| $M$ | number of MD frames (snapshots) averaged over |
| $H_k$ | histogram count collected in bin $k$ |
| $\beta = 1/kT$ | inverse temperature ($k$ = Boltzmann constant) |
| $K,\ U,\ H$ | kinetic, potential and total energy ($H = K + U$) |
| $u(r)$ | pair potential: energy of two particles a distance $r$ apart |
| $\varepsilon,\ \sigma$ | Lennard-Jones well depth and size parameter |
| $r_{\min}$ | bottom of the pair-potential well ($u = -\varepsilon$) |
| $Z_N = \int e^{-\beta U}\,d\mathbf r^N$ | configurational integral (Topic 2: $Q = Z_N/(N!\,\Lambda^{3N})$) |
| $P(\mathbf r^N)$ | probability density of a whole arrangement |
| $P^{(2)}(\mathbf r_1,\mathbf r_2)$ | probability density of the **labelled** pair 1 and 2 |
| $\rho^{(2)}(\mathbf r_1,\mathbf r_2)$ | pair density: **any** particle here, **another** there |
| $g^{(2)}(\mathbf r_1,\mathbf r_2)$ | pair correlation function, $\rho^{(2)}/\rho^2$ |
| $I(r)$ | "crowd integral": weight of all arrangements of the other particles with the pair at distance $r$ |
| $w(r)$ | potential of mean force, $-kT\ln g(r)$ |
| $N_c$ | coordination number (nearest neighbours) |

**Argon numbers used throughout** (illustrative values typical of liquid argon near its boiling point): $\rho = 0.021$ Å⁻³, $T = 85$ K, Lennard-Jones $\varepsilon/k = 120$ K (so $\varepsilon = 0.998$ kJ/mol) and $\sigma = 3.4$ Å, $r_{\min} = 2^{1/6}\sigma = 3.82$ Å.

---

<a name="1"></a>

# 1. The problem g(r) solves

## 1.1 The question

Sit on one particle and look outward. Ask:

> **At a distance r from a particle, how crowded is it, compared with a completely random arrangement at the same overall density?**

The answer, as a function of $r$, is the **radial distribution function g(r)**.

**An everyday picture.** Stand in a crowded hall. If people had been dropped in at random, some would be standing inside you, and the number at each distance would just follow the floor area at that distance. Real people cannot stand inside you, so there is an empty space around you, then a ring of people at about shoulder distance, then a thinner region, then another ring. Far away the crowd looks uniform. g(r) measures how much more or less crowded each distance is than the random case.

![Same ring, same width: random arrangement vs liquid around one particle](figures/fig01_gas_vs_liquid_shell.png)

In the amber ring, the random picture has 4 particles and the liquid has 6: the liquid is 6/4 = 1.5 times as crowded there. Inside the ring, the random picture has 2 particles and the liquid has none: 0 times as crowded. That is g(r) in a nutshell. The real g(r) averages this over every particle and many snapshots (§2).

## 1.2 What the values mean

| $g(r)$ | Meaning |
|---|---|
| $= 1$ | exactly as crowded as random |
| $> 1$ | more crowded than random (a neighbour shell) |
| $< 1$ | emptier than random (the gap between shells) |
| $= 0$ | no particle is ever found there (the overlap core) |

Two limits hold for every liquid: **$g(r) = 0$ for $r \ll \sigma$** (atoms cannot overlap) and **$g(r) \to 1$ as $r \to \infty$** (far away, the chosen particle has no influence, so the surroundings look random at density $\rho$).

## 1.3 Why g(r) matters

1. **It describes liquid structure**, which has no lattice. In MD you compute it all the time (LAMMPS `compute rdf`).
2. **It can be measured**: X-ray and neutron scattering give it.
3. **It gives thermodynamics.** When particles interact in pairs, the energy (§8) and the pressure (§9) of a liquid follow from g(r) alone. A 3N-dimensional integral over all particle positions is replaced by **one function of one variable**.

---

<a name="2"></a>

# 2. Counting neighbours in shells: the working definition

**Goal:** turn "how crowded is it at distance r?" into something you can count.

## 2.1 The shell

Around the chosen particle take a thin spherical shell: inner radius $r$, outer radius $r+\Delta r$, thickness $\Delta r$.

![The shell from r to r + Δr; neighbours whose centres fall inside it are counted](figures/fig02_shell_geometry.png)

**Shell volume** = big sphere minus small sphere:

$$V_{\text{shell}}(r)=\tfrac43\pi\big[(r+\Delta r)^3-r^3\big]\;\approx\;4\pi r^2\,\Delta r$$

The approximation is "area of a sphere × thickness". It is very accurate when $r$ is taken at the **middle** of the shell.

## 2.2 The definition

- **$n(r)$**, the measured count: the average number of other particles whose centres lie in the shell.
- **The random count**: a random arrangement at density $\rho$ would put $\rho\,V_{\text{shell}}$ particles there.

$$\boxed{g(r)=\frac{n(r)}{\rho\,V_{\text{shell}}(r)}\approx\frac{n(r)}{\rho\,4\pi r^2\,\Delta r}}$$

**Why divide by the shell volume?** Shells further out are bigger. Even a random gas has more particles in far shells, simply because there is more room. Dividing by $\rho\,V_{\text{shell}}$ removes that purely geometric growth, so only the structure is left.

## 2.3 Worked example: liquid argon

$\rho = 0.021$ Å⁻³, $\Delta r = 0.1$ Å. The MD counts are illustrative values typical of liquid argon.

| Shell (Å) | $V_{\text{shell}}$ (Å³) | Random count $\rho V_{\text{shell}}$ | MD average count $n$ | $g = n/\text{random}$ |
|---|---|---|---|---|
| 3.0–3.1 | $\tfrac43\pi(3.1^3-3.0^3) = 11.69$ | 0.246 | 0 | **0** |
| 3.7–3.8 | $\tfrac43\pi(3.8^3-3.7^3) = 17.67$ | 0.371 | 1.10 | **2.96** |
| 12.0–12.1 | $\tfrac43\pi(12.1^3-12.0^3) = 182.5$ | 3.83 | 3.85 | **1.00** |

Look at the last row: the far shell holds the **most** particles (3.85), yet $g = 1$. Its large count comes only from its size (182.5 Å³ against 17.67 Å³). The 3.7 Å shell is the truly crowded one, about 3 times random: the first neighbour shell.

## 2.4 Why we average: one look is not enough

Sit on one particle in one snapshot and count in a thin shell. You get a whole number, usually 0 or 1, sometimes 2, and which one is mostly luck. One look is like asking one family how many children it has: the answer is 0, 1, 2 or 3, but none of these is "the typical family". The fix is to look many times and average.

- **Every particle takes a turn as the centre.** In a liquid all particles are equivalent, so each gives a fair sample. One frame of $N$ particles gives $N$ looks.
- **Every frame is used.** Particles move, so each frame is a fresh arrangement. $M$ frames give $N\times M$ looks.

$$n(r)=\frac{\text{sum of all the counts in that shell}}{N\times M}$$

The result is a fraction, like 0.50, even though no single look can give 0.50: like "1.8 children per family".

![One look (particle 11 in frame 1) and the full table of 36 looks: 18/36 = 0.50](figures/fig03_one_look_and_tally.png)

In this example 12 particles sit in a periodic box (as in MD; a shell running off one edge comes back on the opposite edge) and the shell runs from $1.0\sigma$ to $1.2\sigma$. Single looks give 0, 1 or 2; the average over all 36 looks is $n = 18/36 = 0.50$. Two things to notice:

- **Every row sum is even** (10, 4, 4). If particle 3 sees particle 7 in its shell, then 7 sees 3, because the distance is the same both ways. Each pair is counted twice. (This is why the MD code in §2.7 adds 2 per pair.)
- **Turning it into g.** This box is 2D, so the shell is a ring of area $2\pi r\,\Delta r$ instead of $4\pi r^2\Delta r$. Here $\rho = 12/6^2 = 0.333$ per $\sigma^2$ and the ring area is $\pi(1.2^2-1.0^2) = 1.382\,\sigma^2$, so random gives $0.333\times1.382 = 0.46$ and $g \approx 0.50/0.46 = 1.09$. With only 36 looks this is still rough; more looks sharpen it.

A real MD run has thousands of particles and hundreds of frames: millions of looks. That is why a g(r) from MD is a smooth curve.

## 2.5 Changing r: bins and the histogram

Each shell gives **one point** of the curve. The whole g(r) needs every shell: 0–Δr, Δr–2Δr, … out to half the box length. Each shell is called a **bin**. You never run a separate pass per bin: any pair distance falls into exactly one bin, so one pass through all pairs fills every bin at once, like a histogram.

![One look, binned: counts per bin, then each divided by its own random count](figures/fig04_bins_histogram_one_look.png)

Bin 6 needs 8 particles just to reach $g = 1$, because it is the biggest ring. Bin 3 holds only 6, but its random count is only 3.6, so it gives the peak, $6/3.6 = 1.65$. (The drawing shows one look for simplicity; in practice each bin's count is summed over all centres and frames before dividing.)

So **a look gives a whole small histogram**, not one number. In every frame, every particle is a centre and all its neighbours are binned; then the next frame; the average comes at the end:

![Every cell is one look (one centre, one frame) holding a whole histogram; the 12 histograms are averaged bin by bin](figures/fig05_looks_grid_average.png)

For bin 3, the 12 counts add to 18, and $18/12 = 1.50$. Every bin is averaged the same way, separately.

## 2.6 The order of averaging does not matter

For one bin, arrange the per-look values in a table: rows = frames, columns = atoms. You may average the rows first, the columns first, or all cells at once: every cell carries equal weight, so all routes agree.

![One bin: row averages, column averages and the grand average all give 1.87](figures/fig06_row_vs_column_average.png)

- Rows first: $(1.60 + 1.60 + 2.40)/3 = 1.87$
- Columns first: $(1.33 + 1.33 + 2.00 + 2.00 + 2.67)/5 = 1.87$
- All 15 cells: $28/15 = 1.87$

**Three rules.**

1. **Never average across different r.** $g(0.5)$ and $g(1.5)$ are different quantities. Each bin has its own table.
2. **Dividing before or after averaging gives the same result** in NVT, because within one bin $\rho\,V_{\text{shell}}$ is one constant for every atom and frame. Here: total count 14, $n = 14/15 = 0.933$, $g = 0.933/0.5 = 1.87$. Codes usually average the raw counts and divide once. **Exception, NPT:** the volume changes every frame, so $\rho$ does too; divide each frame by its own $\rho$ before averaging over frames.
3. **Label bins by their midpoints** ($0.5, 1.5, 2.5, \dots$ for $\Delta r = 1$), or use the exact shell volume. Using $r = 0$ in $4\pi r^2\Delta r$ divides by zero. With coarse bins the two volume formulas disagree at small r: for the 0–1 bin, $4\pi(0.5)^2(1) = 3.14$ against the exact $\tfrac43\pi(1^3) = 4.19$; for the 9–10 bin, 1134 against 1135. The exact formula is always safe.

Each frame's own g(r) is noisy; the average over frames is smooth. For a system in equilibrium, g(r) is **one fixed function**: the frame-to-frame jumps are noise around it, just as the instantaneous kinetic temperature in MD jumps every step while the temperature of the run is its average. With $N = 5$ the jumps are large; with $N = 10{,}000$ a single frame already averages over 10,000 centres and barely changes. (If the per-frame values **drift** instead of jumping around a fixed value, the system is not in equilibrium, and one averaged g(r) over the whole run does not describe it.)

![Each frame's curve is noisy; their average over frames is g(r)](figures/fig07_frame_curves_average.png)

## 2.7 The recipe an MD code uses

Two more symbols: $M$ = number of frames, $r_{ij}$ = distance between particles $i$ and $j$ (minimum-image convention).

```
for each frame m = 1 … M:
    for each centre i = 1 … N:
        for each other particle j ≠ i:
            r_ij = distance(i, j)        (minimum image)
            k    = bin that r_ij falls in
            H[k] = H[k] + 1
n(r_k) = H[k] / (N × M)                  (average over all N×M looks)
g(r_k) = n(r_k) / (ρ × V_shell,k)
```

Faster but identical: loop over pairs $i<j$ only and add **2** to the bin (each pair is seen once from $i$ and once from $j$).

**Stop at $L/2$** (half the box length). With periodic boundaries, distances beyond $L/2$ are no longer unique: a particle there is closer to one of the centre's periodic images. Nothing is lost, because in a liquid g(r) has settled to 1 within a few molecular diameters (about 12–15 Å for argon).

**Why not one centre per frame?** It would give the same answer eventually, but each frame would give 1 look instead of $N$, so you would need $N$ times more frames for the same smoothness.

---

<a name="3"></a>

# 3. Reading a g(r) curve

**Goal:** look at a g(r) and say what kind of matter it describes and what each feature means.

## 3.1 The features of a liquid's g(r)

| Feature | Where (liquid argon) | Physical meaning |
|---|---|---|
| Core, $g = 0$ | $r$ below about $0.9\sigma$ | strong repulsion: atoms cannot overlap |
| First peak, $g \approx 3$ | $r \approx 1.1\sigma$ (about 3.7 Å) | nearest neighbours pile up near the bottom of the attractive well; 3 times as many as random |
| First minimum, $g \approx 0.6$ | $r \approx 1.5\sigma$ | the first shell pushes the next one out, leaving a depleted gap; it marks the outer edge of the first shell |
| Second, third peaks | $r \approx 2\sigma,\ 3\sigma$ | shells of neighbours-of-neighbours, each weaker because small positional errors add up shell after shell |
| $g \to 1$ | beyond about $3$–$4\sigma$ | the chosen particle has no influence that far out |

**Reading a value.** "$g = 2.9$ at 3.8 Å" means: **on average**, there are 2.9 times more particles 3.8 Å from a particle than an ideal gas **at the same density** would have there. "Same density" matters: g compares against $\rho$, the liquid's own average density.

## 3.2 Gas, liquid, crystal

![g(r) of a dilute gas, a liquid and an fcc crystal of the same kind of particle](figures/fig08_gas_liquid_crystal.png)

- **Dilute gas:** the core, one bump, then flat at 1. Particles rarely meet more than one other at a time, so no shells form (derived in §6).
- **Liquid:** a few damped oscillations that die out within a few $\sigma$. This is **short-range order**.
- **Crystal:** sharp peaks at the fixed lattice distances, $g = 0$ between them, and peaks at every distance. This is **long-range order**. Heating broadens the peaks but they do not fade away.

## 3.3 Two trends

- **Higher temperature** → lower, broader peaks (thermal motion smears the shells; §6.5 shows this exactly for a gas).
- **Higher density** → higher, sharper peaks (particles are packed tighter).

---

<a name="4"></a>

# 4. Counting nearest neighbours: the coordination number

**Goal:** answer "how many nearest neighbours does a particle have, on average?" This is the **coordination number $N_c$**.

**The idea:** the first shell runs from $r = 0$ out to the **first minimum** $r_{\min}^{(g)}$ of g(r). Count everything inside it.

**From §2.** $g = n/(\rho\,4\pi r^2\Delta r)$ turned around gives the average count in one bin:

$$n(r_k)=\underbrace{\rho\,g(r_k)}_{\text{local density}}\times\underbrace{4\pi r_k^2\,\Delta r}_{\text{shell volume}}$$

$\rho\,g(r)$ is the **local density** at distance $r$: the overall density, raised or lowered by g. Local density × shell volume = number in the shell. Adding the bins of the first shell:

$$N_c=\sum_{\text{bins up to first minimum}}\rho\,g(r_k)\,4\pi r_k^2\,\Delta r\quad\xrightarrow{\Delta r\to0}\quad\boxed{N_c=\int_0^{r_{\min}^{(g)}}\rho\,g(r)\,4\pi r^2\,dr}$$

## 4.1 Worked example: liquid argon

$\rho = 0.021$ Å⁻³, $\Delta r = 0.25$ Å, so $\rho\cdot4\pi\cdot\Delta r = 0.021\times12.566\times0.25 = 0.06597$ Å⁻². The g values are illustrative values typical of liquid argon; the first minimum is at 5.25 Å.

| Bin (Å) | Midpoint $r$ | $g$ | $r^2$ | $n = 0.06597\times r^2\times g$ |
|---|---|---|---|---|
| 3.00–3.25 | 3.125 | 0.05 | 9.77 | 0.03 |
| 3.25–3.50 | 3.375 | 1.30 | 11.39 | 0.98 |
| 3.50–3.75 | 3.625 | 2.90 | 13.14 | 2.51 |
| 3.75–4.00 | 3.875 | 2.40 | 15.02 | 2.38 |
| 4.00–4.25 | 4.125 | 1.60 | 17.02 | 1.80 |
| 4.25–4.50 | 4.375 | 1.05 | 19.14 | 1.33 |
| 4.50–4.75 | 4.625 | 0.78 | 21.39 | 1.10 |
| 4.75–5.00 | 4.875 | 0.66 | 23.77 | 1.03 |
| 5.00–5.25 | 5.125 | 0.62 | 26.27 | 1.07 |
| | | | **Sum** | **12.2** |

![Top: g(r) in bins, first shell in teal. Bottom: the count in each bin; the teal bars add to 12.2](figures/fig09_coordination_bins.png)

**The last three bins** have $g < 1$, yet each still holds about one atom, because those shells are large ($r^2$ has more than doubled since the peak). In the top panel the shell looks finished by 4.5 Å; the bottom panel shows it is not. So $N_c$ depends a little on where you stop: cutting at 5.0 Å gives 11.2. Stopping at the first minimum is the convention.

**Why about 12?** The most equal spheres that can touch one sphere is 12 (the close-packed fcc/hcp arrangement). Liquid argon is only about 10–15 % less dense than solid argon, so locally each atom is still nearly close-packed. What the liquid loses is the **regular arrangement** of its neighbours, not their number.

**Compare with an ideal gas** at the same density and cutoff: $g = 1$ everywhere, so $N_c = \rho\cdot\tfrac43\pi r^3 = 0.021\times4.189\times5.25^3 = 12.7$, slightly **more** than the liquid's 12.2. The ideal gas also puts about $0.021\times4.189\times3.25^3 \approx 3$ particles inside 3.25 Å, where the liquid has none. **The liquid's first peak is not extra particles: it is particles moved out of the core and piled up just outside it.**

**In MD:** LAMMPS `compute rdf` outputs $r$, $g(r)$ and the **running coordination number** (the same integral from 0 up to each $r$); read it at the first minimum.

---

<a name="5"></a>

# 5. Where g(r) comes from: the derivation from the NVT ensemble

**Why this section exists.** §2 defined g(r) by counting, which gives numbers for one simulation. Here we write g(r) as a **formula** that comes straight from the NVT ensemble of Topic 2. That formula is what §6–§9 use to get the dilute-gas limit, the energy and the pressure.

## 5.1 The plan: four moves

![The four moves: whole snapshot → keep two particles → compare with random → depends only on distance](figures/fig10_step4_roadmap.png)

1. **Whole snapshot.** Write how likely one arrangement of **all N** particles is.
2. **Keep only two.** Add up over every position of all the other particles, so only the positions of particles 1 and 2 remain.
3. **Compare with random.** Divide by what an ideal gas would give.
4. **Only distance matters.** A liquid is the same everywhere and in every direction, so the ratio can only depend on the distance between the pair.

**Link to MD counting:** an NVT run visits each arrangement about as often as its probability says. Counting pairs over many frames (§2) is a way of **measuring** move 2 from samples. The formula and the counting give the same g(r) by two routes.

## 5.2 Move 1: the probability of a whole snapshot

### A small example first

Take 2 particles on a line and three arrangements: far apart ($U = 0$), at a comfortable distance near the well bottom ($U = -\varepsilon$), and overlapping ($U = +5\varepsilon$). Set $kT = \varepsilon$.

![Weights, normalising sum and probabilities of three arrangements](figures/fig11_snapshot_probabilities.png)

Each arrangement gets a **Boltzmann weight**, the weights are added, and each arrangement's probability is its share:

$$w=e^{-\beta U},\qquad Z=\sum_{\text{all arrangements}}w=1+2.72+0.0067=3.73,\qquad P=\frac wZ$$

The comfortable arrangement is 2.72 times as likely as "far apart", and overlap almost never happens (0.002). Heat to $kT = 2\varepsilon$: the weights become $1,\ e^{0.5} = 1.65,\ e^{-2.5} = 0.082$, $Z = 2.73$, and $P = 0.37,\ 0.60,\ 0.030$. Overlap becomes about 15 times more likely: at higher T, particles push further into each other's cores, so the edge of the core in g(r) gets softer.

### The same for a real fluid

Positions are continuous, so there are infinitely many arrangements and the sum becomes an integral over every position. First the NVT probability density over positions **and** momenta (Topic 2):

$$f(\mathbf p^N,\mathbf r^N)=\frac{e^{-\beta H}}{\displaystyle\int\!\!\int e^{-\beta H}\,d\mathbf p^N\,d\mathbf r^N},\qquad H=K(\mathbf p^N)+U(\mathbf r^N),\quad K=\sum_{i=1}^N\frac{\mathbf p_i^2}{2m}$$

Because $H$ is a sum, its Boltzmann factor is a product: $e^{-\beta H}=e^{-\beta K}\,e^{-\beta U}$. Integrate $f$ over all momenta. The top gives $\big(\int e^{-\beta K}d\mathbf p^N\big)\,e^{-\beta U}$; the bottom gives $\big(\int e^{-\beta K}d\mathbf p^N\big)\big(\int e^{-\beta U}d\mathbf r^N\big)$. The momentum factor is the **same number** on top and bottom, so it cancels:

$$\boxed{P(\mathbf r_1,\dots,\mathbf r_N)=\frac{e^{-\beta U(\mathbf r_1,\dots,\mathbf r_N)}}{Z_N}},\qquad Z_N=\int\!\!\cdots\!\!\int e^{-\beta U}\,d\mathbf r_1\cdots d\mathbf r_N$$

**Probability density.** For a continuous position, the probability of one exact point is zero, so we ask about a tiny volume: probability = density × volume. (1D example: a particle spread evenly over a box of length 10 nm has density $0.1$ nm⁻¹; the probability of finding it within any 0.2 nm stretch is $0.1\times0.2 = 0.02$.) So:

$$P\,d\mathbf r_1\cdots d\mathbf r_N=\text{Prob}\big(\text{1 in } d\mathbf r_1\text{ at }\mathbf r_1,\ \text{AND 2 in } d\mathbf r_2\text{ at }\mathbf r_2,\ \dots,\ \text{AND } N \text{ in } d\mathbf r_N \text{ at } \mathbf r_N\big)$$

**Check:** $\int P\,d\mathbf r^N = Z_N/Z_N = 1$.

**Link to MD:** an NVT run visits arrangements in proportion to $P$. Overlapping arrangements have tiny weight and essentially never appear in a trajectory. That is exactly why $g(r) = 0$ in the core.

## 5.3 Move 2: keep only two particles (integrating out)

**The problem with move 1:** $P$ depends on $3N$ coordinates (3000 numbers for 1000 argon atoms), far more than we need. We only want to know where **two** particles are.

### Why we integrate a probability

We want the probability of an event that **does not say** where particles 3 to N are. Such an event happens in many separate ways (particle 3 here, or there, …). When an event can happen in several **separate** ways, its probability is the **sum** of the probabilities of those ways.

**Two dice.** Roll a red die and a blue one; each of the 36 outcomes has probability 1/36. "Red shows 6", whatever blue shows, happens in 6 separate ways (blue = 1, …, 6):

$$P(\text{red}=6)=\sum_{b=1}^{6}P(\text{red}=6\ \text{AND}\ \text{blue}=b)=6\times\frac{1}{36}=\frac16,\qquad\text{in general}\qquad\boxed{P(A)=\sum_{\text{all }b}P(A\ \text{AND}\ B=b)}$$

**Two particles on 4 sites.** Particles 1 and 3 sit on a row of 4 sites (one per site); each neighbouring pair doubles the weight. There are 12 arrangements with total weight $Z = 18$. The table lists the **joint** probabilities; adding down a column gives the probability of particle 1 on that site wherever particle 3 is:

![Adding down each column of the joint table: 4/18, 5/18, 5/18, 4/18](figures/fig12_marginal_column_sums.png)

$$P(\text{1 on site 2})=\sum_{c}P(\text{1 on 2 AND 3 on } c)=\frac{2}{18}+0+\frac{2}{18}+\frac{1}{18}=\frac{5}{18}$$

Particle 3's position is gone from the answer, but its **effect** stays: the middle sites (5/18) beat the end sites (4/18), because there particle 3 can sit next to particle 1 on either side. And the four column sums add to $18/18 = 1$.

### The worked example: 3 particles on 5 sites

Three particles on a row of 5 sites, one per site; each neighbouring pair doubles the weight. All $5\times4\times3 = 60$ arrangements together weigh $Z = 150$. Fix particles 1 and 2, let particle 3 take each free site, and add:

![Summing out particle 3: side by side gives 10/150, far apart gives 5/150](figures/fig13_five_sites_summing_out.png)

How a weight is found: count neighbouring pairs and double once per pair. Left column, first row: 3 (site 1) touches 1 (site 2), and 1 touches 2 (site 3): 2 pairs, $w = 2\times2 = 4$. With $a, b, c$ the sites of particles 1, 2, 3:

$$P(a,b,c)=\frac{w(a,b,c)}{Z},\qquad P^{(2)}(a,b)=\sum_{c}P(a,b,c)$$

$$P^{(2)}(2,3)=\frac{4+4+2}{150}=\frac{10}{150}=0.067,\qquad P^{(2)}(1,5)=\frac{2+1+2}{150}=\frac{5}{150}=0.033,\qquad P^{(2)}(1,3)=\frac{4+2+1}{150}=\frac{7}{150}=0.047$$

Side by side is **twice** as likely as far apart: the attraction shows up directly in the pair probability.

### The same for a real fluid

Particle 3 can be anywhere in the volume, and there are $N-2$ "others". Each sum over sites becomes an integral over a position:

![Hold particles 1 and 2 fixed; try every position of particle 3 (and 4, 5, …) and add up](figures/fig14_integrating_out.png)

$$\boxed{P^{(2)}(\mathbf r_1,\mathbf r_2)=\int\!\!\cdots\!\!\int P(\mathbf r_1,\dots,\mathbf r_N)\,d\mathbf r_3\cdots d\mathbf r_N=\frac{1}{Z_N}\int\!\!\cdots\!\!\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N}$$

**Meaning:** $P^{(2)}\,d\mathbf r_1\,d\mathbf r_2$ = probability that particle 1 is in $d\mathbf r_1$ at $\mathbf r_1$ **and** particle 2 is in $d\mathbf r_2$ at $\mathbf r_2$, with all others anywhere. This "adding over the others" is called **integrating out** particles 3 to N. The others still act on 1 and 2 through $U$ inside the integral: only **where** they are is no longer recorded.

**Why "one integral per particle"?** Think of the full probability as a table with **one axis per particle** (N axes). We keep the axes of particles 1 and 2 and add along every other axis: once for particle 3, once for 4, …, N − 2 integrals in all. Adding along every axis, 1 and 2 included, adds the whole table and gives 1: $\int\!\int P^{(2)}\,d\mathbf r_1\,d\mathbf r_2 = 1$.

## 5.4 Move 3a: identical particles, the pair density

$P^{(2)}$ is about **labelled** particles: particle **number 1** at $\mathbf r_1$, **number 2** at $\mathbf r_2$. In a liquid all atoms are identical; the useful question is whether **some** particle is at $\mathbf r_1$ and **some other** particle at $\mathbf r_2$.

**Warm-up with one particle.** The labelled density of particle 1 in a uniform fluid is $P^{(1)} = 1/V$. Any of the $N$ particles could be the one at $\mathbf r$, each with the same $1/V$:

$$\rho^{(1)}(\mathbf r)=N\,P^{(1)}(\mathbf r)=\frac NV=\rho\qquad(N=3,\ V=10:\ \ 3\times0.1=0.3)$$

**Now pairs.** With 3 identical particles and two small regions A (around $\mathbf r_1$) and B (around $\mathbf r_2$), "some particle in A, another in B" happens in these ways:

![The six labelled ways for 3 particles: 3 choices for A, then 2 left for B](figures/fig15_pair_density_six_ways.png)

1. **Counting:** 3 choices for A, then only 2 left for B (the one in A cannot also be in B): $3\times2 = 6$; in general $N(N-1)$.
2. **Equal probabilities:** swapping labels does not change $U$, so every way has the same probability $P^{(2)}\,dA\,dB$.
3. **So we add them:**

$$\boxed{\rho^{(2)}(\mathbf r_1,\mathbf r_2)=N(N-1)\,P^{(2)}(\mathbf r_1,\mathbf r_2)=\frac{N(N-1)}{Z_N}\int\!\!\cdots\!\!\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N}$$

**Meaning:** $\rho^{(2)}\,d\mathbf r_1\,d\mathbf r_2$ = the **average number of pairs** with one particle in $d\mathbf r_1$ and another in $d\mathbf r_2$ (for tiny regions also the probability of finding such a pair). Units: 1/volume². **Check:** $\int\!\int\rho^{(2)}\,d\mathbf r_1\,d\mathbf r_2 = N(N-1)$, the number of ordered pairs.

**Why bother, if $N(N-1)$ cancels in g (§5.5)?** Because $\rho^{(2)}$ is a **physical count of pairs**. MD counts every particle as a centre (§2), which is counting pairs; and the energy (§8) and pressure (§9) come from adding over all pairs.

## 5.5 Move 3b: the random reference, and the definition of g⁽²⁾

**Random = ideal gas, $U = 0$.** Then $e^{-\beta U} = 1$ and each position integral gives $\int d\mathbf r_i = V$:

$$Z_N=V^N,\qquad P^{(2)}_{\text{ideal}}=\frac{V^{N-2}}{V^N}=\frac{1}{V^2}=\frac1V\times\frac1V$$

(each particle is spread evenly with density $1/V$, independently, and independent probabilities multiply). Then

$$\rho^{(2)}_{\text{ideal}}=\frac{N(N-1)}{V^2}=\rho^2\Big(1-\frac1N\Big)\approx\rho^2$$

**Numbers.** $N = 3$, $V = 10$: $P^{(2)} = 0.01$, $\rho^{(2)} = 6\times0.01 = 0.06$ against $\rho^2 = 0.09$, ratio $2/3 = 1 - \tfrac13$. $N = 4$, $V = 20$: 12 ways, $P^{(2)} = 0.0025$, $\rho^{(2)} = 0.03$ against $\rho^2 = 0.04$, ratio $0.75 = 1-\tfrac14$. Once one particle is used up in A, fewer remain for B. With $N = 1000$ the factor is 0.999, so for a liquid $\rho^{(2)}_{\text{ideal}} = \rho^2$.

**The definition: actual pairs ÷ random pairs.**

$$\boxed{g^{(2)}(\mathbf r_1,\mathbf r_2)=\frac{\rho^{(2)}(\mathbf r_1,\mathbf r_2)}{\rho^2}=\frac{N(N-1)}{\rho^2\,Z_N}\int\!\!\cdots\!\!\int e^{-\beta U(\mathbf r^N)}\,d\mathbf r_3\cdots d\mathbf r_N}$$

Both top and bottom have units 1/volume², so $g^{(2)}$ is a **pure number**. Since $N(N-1)$ sits in both the actual and the random pair density, $g^{(2)} = V^2P^{(2)}$ up to the tiny $(1-1/N)$.

**The same ratio in the 5-site example.** With no interaction every weight is 1, $Z = 60$, and for any placement of 1 and 2 particle 3 has 3 free sites, so $P^{(2)}_{\text{random}} = 3/60 = 0.05$:

![Pair probability of three placements against the random value 0.05: ratios 1.33, 0.93, 0.67](figures/fig16_pair_probability_vs_random.png)

Above 1 side by side (attraction pulls the pair together), below 1 far apart: already a tiny g.

**For liquid argon** ($\rho^2 = 0.021^2 = 4.41\times10^{-4}$ Å⁻⁶), the random line is the same at every separation; g measures the actual pair density in units of it:

![Actual pair density at four separations against the random value ρ²](figures/fig17_pair_density_vs_random_argon.png)

At 3.7 Å: $\rho^{(2)} = 2.9\times4.41\times10^{-4} = 1.28\times10^{-3}$ Å⁻⁶, 2.9 times as many pairs as random.

## 5.6 Move 4: only the distance matters

- **A liquid is the same everywhere (homogeneous).** Shifting a pair (A → B) changes nothing, so $g^{(2)}$ depends only on the separation $\mathbf r_2-\mathbf r_1$: 6 numbers → 3.
- **A liquid is the same in every direction (isotropic).** Rotating a pair (A → C) changes nothing, so only its length matters: 3 numbers → 1.

![Shifted (B) or rotated (C), a pair at the same distance has the same g as A](figures/fig18_homogeneous_isotropic.png)

$$\boxed{g^{(2)}(\mathbf r_1,\mathbf r_2)=g\big(\lvert\mathbf r_2-\mathbf r_1\rvert\big)=g(r)}$$

## 5.7 This is the same g(r) as the counting definition

$\rho^{(2)}\,d\mathbf r_1\,d\mathbf r_2$ is the average number of pairs with one particle in $d\mathbf r_1$ and another in $d\mathbf r_2$. The average number of particles in $d\mathbf r_1$ is $\rho\,d\mathbf r_1$. Divide, and you get the average number of **other** particles in $d\mathbf r_2$ **per particle at $\mathbf r_1$**:

$$\frac{\rho^{(2)}\,d\mathbf r_1\,d\mathbf r_2}{\rho\,d\mathbf r_1}=\frac{\rho^2\,g(r)}{\rho}\,d\mathbf r_2=\rho\,g(r)\,d\mathbf r_2$$

So **$\rho\,g(r)$ is the density of other particles at distance $r$ from a given particle**: the "local density" of §4. Take $d\mathbf r_2$ to be a whole spherical shell (volume $4\pi r^2\Delta r$):

$$n(r)=\rho\,g(r)\,4\pi r^2\,\Delta r\qquad\Longleftrightarrow\qquad g(r)=\frac{n(r)}{\rho\,4\pi r^2\,\Delta r}$$

which is exactly the counting definition of §2.

**Example.** Liquid argon, $g(3.7\ \text{Å}) = 2.9$: the density of other atoms at 3.7 Å from an atom is $0.021\times2.9 = 0.061$ Å⁻³, and the shell 3.7–3.8 Å holds $0.061\times17.67 = 1.08$ atoms, the same as the 1.10 counted in §2.3.

## 5.8 The form an MD code evaluates

Two symbols: $\langle\cdots\rangle$ is the NVT ensemble average (in MD, the average over frames); $\delta(r-r_{ij})$ is a spike of area 1 at $r = r_{ij}$, which, integrated over a bin, gives 1 if $r_{ij}$ is in the bin and 0 otherwise ("add 1 to the bin").

$$g(r)=\frac{1}{\rho\,N\,4\pi r^2}\Big\langle\sum_{i=1}^{N}\sum_{j\neq i}\delta(r-r_{ij})\Big\rangle$$

Read it from the inside: for every centre $i$ and every other particle $j$, put a count at $r_{ij}$; average over frames; divide by $N$ (the centres) and by $\rho\,4\pi r^2$ (random expectation per unit shell thickness). As a histogram, with $H_k$ the total count in bin $k$:

$$g(r_k)=\frac{H_k}{N\,M\,\rho\,V_{\text{shell},k}}$$

## 5.9 A check: normalisation

Put $\rho^{(2)} = \rho^2g(r_{12})$ into the check of §5.4. Integrating over $\mathbf r_1$ gives a factor $V$, and $\rho^2V = \rho N$:

$$\int\!\!\int\rho^2g(r_{12})\,d\mathbf r_1\,d\mathbf r_2=N(N-1)\ \Longrightarrow\ \rho N\int_0^\infty g(r)\,4\pi r^2\,dr=N(N-1)\ \Longrightarrow\ \boxed{\int_0^\infty\rho\,g(r)\,4\pi r^2\,dr=N-1}$$

Add up all the shells around one particle and you find every **other** particle: $N-1$, because the centre never counts itself ($j \neq i$).

## 5.10 The whole chain

![From the NVT distribution to the g(r) computed in MD](figures/fig19_full_chain.png)

$$f\;\xrightarrow{\ \int d\mathbf p^N\ }\;P(\mathbf r^N)=\frac{e^{-\beta U}}{Z_N}\;\xrightarrow{\ \int d\mathbf r_3\cdots d\mathbf r_N\ }\;P^{(2)}\;\xrightarrow{\ \times N(N-1)\ }\;\rho^{(2)}\;\xrightarrow{\ \div\rho^2\ }\;g^{(2)}\;\xrightarrow{\text{uniform, isotropic}}\;g(r)$$

| Quantity | Meaning | Units | Integrates to |
|---|---|---|---|
| $P(\mathbf r^N)$ | one whole arrangement | 1/volume$^N$ | 1 |
| $P^{(2)}$ | labelled particles 1 and 2 | 1/volume² | 1 |
| $\rho^{(2)}$ | any pair | 1/volume² | $N(N-1)$ |
| $g^{(2)},\ g(r)$ | actual ÷ random | none | $\int\rho g\,4\pi r^2dr = N-1$ |

---

<a name="6"></a>

# 6. A case solvable by hand: the dilute gas, g = e^(−βu)

**The problem.** The exact formula of §5,

$$g(r_{12})=\frac{N(N-1)}{\rho^2 Z_N}\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N,$$

cannot be done by hand for a liquid: $N-2$ integrals, with every particle interacting with every other. So we ask: (1) is there **any** situation where g(r) can be calculated with pen and paper, and (2) there, how is g(r) connected to the **force between two atoms**?

**A picture.** Two people in a huge, nearly empty hall: how close they stand depends only on the two of them. In a crowded hall, other people push them together or keep them apart. The empty hall is the dilute gas (this section); the crowded hall is the liquid (§6.3 and §7).

## 6.1 The pair potential u(r)

**$u(r)$** is the energy of **two** atoms whose centres are a distance $r$ apart. For argon:

- **Very close:** large and positive. Electron clouds overlap: strong repulsion.
- **A little further:** negative. A weak attraction (dispersion) forms a **well**.
- **Far away:** zero. The atoms do not feel each other.

The Lennard-Jones form:

$$u(r)=4\varepsilon\left[\left(\frac{\sigma}{r}\right)^{12}-\left(\frac{\sigma}{r}\right)^{6}\right]$$

**$\varepsilon$** is the well depth (argon: $\varepsilon/k = 120$ K). **$\sigma$** is where $u = 0$, roughly the atom's diameter (argon: 3.4 Å). The well bottom is at $r_{\min} = 2^{1/6}\sigma = 3.82$ Å, where $u = -\varepsilon$.

## 6.2 Two atoms alone in a big box

Put only two argon atoms in a box of volume $V$ much bigger than the atoms. There is one pair, so $U = u(r_{12})$.

**Step A: probability of an arrangement** (§5.2). There are no other particles to integrate out, so this is already the pair probability:

$$P(\mathbf r_1,\mathbf r_2)=\frac{e^{-\beta u(r_{12})}}{Z_2},\qquad Z_2=\int\!\!\int e^{-\beta u(r_{12})}\,d\mathbf r_1\,d\mathbf r_2$$

**Step B: work out $Z_2$.** Put atom 1 anywhere (factor $V$), then atom 2 at every separation from it:

$$Z_2=V\int e^{-\beta u(r)}\,d\mathbf r$$

$u$ is non-zero only within about 10 Å of atom 1; everywhere else $e^{-\beta u} = 1$. So the integral is almost exactly the box volume: the region near atom 1 changes it by only about 50 Å³, against about $10^{12}$ Å³ for a 1 μm box. Hence $Z_2 \approx V^2$.

**Step C: compare with random** (§5.5). With $u = 0$, $P_{\text{random}} = 1/V^2$:

$$\frac{P(\mathbf r_1,\mathbf r_2)}{P_{\text{random}}}=\frac{e^{-\beta u(r_{12})}/V^2}{1/V^2}\qquad\Longrightarrow\qquad\boxed{g(r)=e^{-\beta u(r)}}$$

**In words:** for two atoms alone, how often they are found at distance $r$, compared with random, is the **Boltzmann factor of their own pair energy** at that distance.

![Top: the Lennard-Jones u(r) of argon. Bottom: g(r) = e^(−u/kT) at 300 K. Dotted lines link σ and r_min](figures/fig20_lj_u_and_dilute_g.png)

**Reading the two panels together** (300 K, so $\varepsilon/kT = 120/300 = 0.40$):

| $r$ (Å) | $u/\varepsilon$ | $\beta u = 0.40\times u/\varepsilon$ | $g = e^{-\beta u}$ | Meaning |
|---|---|---|---|---|
| 3.0 | +9.49 | +3.79 | 0.02 | strong repulsion: almost never this close |
| 3.2 | +2.52 | +1.01 | 0.36 | still repulsive |
| 3.4 ($=\sigma$) | 0 | 0 | 1.00 | $u = 0$: exactly random |
| 3.82 ($=r_{\min}$) | −1 | −0.40 | 1.49 | attraction: the peak, $e^{\varepsilon/kT}$ |
| 4.5 | −0.61 | −0.24 | 1.27 | still inside the well |
| 5.0 | −0.36 | −0.14 | 1.15 | weak attraction |
| 7.0 | −0.05 | −0.02 | 1.02 | almost random |

g(r) is like an upside-down u(r): high energy → low g, low energy → high g. And there is **only one peak**: with two atoms nobody else can build a second shell.

## 6.3 Many atoms: the crowd factor

**Pairwise additivity.** Assume the total energy is the sum of all pair energies. For 3 atoms $U = u(r_{12})+u(r_{13})+u(r_{23})$; in general

$$U=\sum_{i\lt j}u(r_{ij})$$

**Step 1: split off the pair we care about.**

$$U=u(r_{12})+U_{\text{rest}}$$

$U_{\text{rest}}$ holds **every other pair**: the links between the pair and the others ($u_{13}, u_{23}, u_{14}, u_{24},\dots$) and the pairs among the others only ($u_{34}, u_{35},\dots$). With 4 atoms there are 6 pairs: one is split off and five stay in $U_{\text{rest}}$:

![4 atoms: u₁₂ comes out; u₁₃, u₁₄, u₂₃, u₂₄ and u₃₄ make up U_rest](figures/fig21_pair_energy_split.png)

$$U=\underbrace{u_{12}}_{\text{taken out}}+\underbrace{u_{13}+u_{14}+u_{23}+u_{24}+u_{34}}_{U_{\text{rest}}}$$

(With $N$ atoms there are $N(N-1)/2$ pairs, so $U_{\text{rest}}$ has $N(N-1)/2-1$ terms: for $N = 5$, 9 terms, of which 6 link to atom 1 or 2.)

**Step 2: take $u(r_{12})$ out of the integral.** The exponential of a sum is a product, $e^{-\beta U}=e^{-\beta u(r_{12})}\,e^{-\beta U_{\text{rest}}}$. In $\int\cdots d\mathbf r_3\cdots d\mathbf r_N$ atoms 1 and 2 are **held fixed** and only 3 to N move, so $u(r_{12})$ does not change during the integration: it behaves like a constant and comes out (just as $\int y^2x\,dx = y^2\int x\,dx$):

$$\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N=e^{-\beta u(r_{12})}\underbrace{\int e^{-\beta U_{\text{rest}}}\,d\mathbf r_3\cdots d\mathbf r_N}_{\equiv\ I(r_{12})}$$

($u(r_{12})$ is **not** a constant in general: it changes with $r$, which is the whole point of g(r). It is constant only **for this integral**.)

**What $I(r)$ means:** hold atoms 1 and 2 a distance $r$ apart; $I(r)$ is the total Boltzmann weight of **all the ways the other atoms can arrange themselves** around them: "how comfortable the crowd is with the pair at that distance". In a uniform liquid it depends only on $r$. The links $u_{13}, u_{23},\dots$ involve atoms 1 and 2, which is why $I$ can depend on $r$ at all.

**Step 3: fix the constant.** So far

$$g(r)=\underbrace{\frac{N(N-1)}{\rho^2Z_N}}_{A}\;e^{-\beta u(r)}\;I(r)$$

**$A$ is one unknown constant**, the same at every $r$ ($N$, $\rho$, $Z_N$ do not depend on $r$). It contains $Z_N$, which we cannot compute, so we find $A$ from a distance where we **know** the answer. Far apart ($r\to\infty$):

1. $g \to 1$: atoms that far apart do not affect each other, so the pair looks random.
2. $u \to 0$, so $e^{-\beta u}\to e^0 = 1$.
3. $I(r)\to I(\infty)$, a fixed number: once 1 and 2 are far apart, each has its own separate crowd, and moving them further apart changes nothing.

$$1=A\times1\times I(\infty)\qquad\Longrightarrow\qquad A=\frac{1}{I(\infty)}$$

(Like calibrating a thermometer with an unknown scale factor: put it in ice water, where you know the answer is 0 °C, and that one known point fixes the factor.) Substituting, the impossible $Z_N$ disappears:

$$\boxed{g(r)=e^{-\beta u(r)}\times\underbrace{\frac{I(r)}{I(\infty)}}_{\text{crowd factor}}}\qquad\text{(exact)}$$

**g = (the pair's own Boltzmann factor) × (how the crowd feels about that distance).** Dividing by $I(\infty)$ does not change the shape of the curve, only its scale, so that it levels off at 1; only the **ratio** $I(r)/I(\infty)$ matters (doubling every $I$, $I(\infty)$ included, changes nothing).

![Dividing by I(∞): same shape, now levelling off at 1](figures/fig22_normalise_by_I_infinity.png)

## 6.4 Dilute gas: the crowd factor is 1

$u$ is noticeably non-zero only within about 7 Å, a sphere of $\tfrac43\pi(7)^3 = 1437$ Å³. How many other atoms are usually that close to an atom?

- **Argon gas, 1 bar, 300 K:** $\rho = P/kT = 2.4\times10^{-5}$ Å⁻³, so about $2.4\times10^{-5}\times1437 \approx$ **0.03 atoms**.
- **Liquid argon:** $\rho = 0.021$ Å⁻³, so about $0.021\times1437 \approx$ **30 atoms**.

![Dilute gas: the range of u around the pair is empty. Liquid: it is always crowded](figures/fig23_crowd_gas_vs_liquid.png)

In the gas, the links in $U_{\text{rest}}$ are zero almost all the time, so $I(r)$ does not depend on $r$: $I(r)/I(\infty) = 1$, and $g = e^{-\beta u}$ (§6.2) holds for many atoms too. In the liquid, about 30 atoms are always within range; how comfortably they pack around the pair depends strongly on $r$, so the crowd factor rises and falls with $r$. That is what makes the second peak and the barrier between shells.

**Example (liquid argon, 85 K, r = 5.3 Å):** $u = -0.37\,kT$ and a crowd factor of 0.43 give $g = e^{0.37}\times0.43 = 0.62$, the g ≈ 0.6 at the first minimum of the liquid's g(r).

## 6.5 What g = e^(−βu) predicts

All of these come from $g = e^{-u/kT}$ comparing $u$ with $kT$:

1. **Peak height $= e^{\varepsilon/kT}$** (at the well bottom $u = -\varepsilon$). Lower T → taller peak: attraction wins against thermal motion.
2. **The core edge moves inward at higher T.** Define the edge as where $g = 0.5$, i.e. $u/kT = \ln2 = 0.693$. Larger $kT$ lets atoms climb further up the repulsive wall.
3. **g reaches 1 sooner at higher T**: the weak attractive tail becomes small compared with $kT$.

Argon ($\varepsilon/k = 120$ K, $\sigma = 3.4$ Å); the core edge solves $4\varepsilon[(\sigma/r)^{12}-(\sigma/r)^6] = 0.693\,kT$ for $r$:

| T | $\varepsilon/kT$ | Peak $e^{\varepsilon/kT}$ | Core edge ($g = 0.5$) | $g$ at 5 Å |
|---|---|---|---|---|
| 120 K | 1.00 | 2.72 | 3.32 Å | 1.43 |
| 300 K | 0.40 | 1.49 | 3.24 Å | 1.15 |
| 600 K | 0.20 | 1.22 | 3.16 Å | 1.07 |

![Dilute argon at 120, 300 and 600 K; dots mark the core edge](figures/fig24_dilute_g_three_temperatures.png)

The core edge moves only about 0.16 Å for a 5-fold change of T: the repulsive wall ($r^{-12}$) is so steep that extra thermal energy pushes atoms in only slightly. (Example: the peak is exactly 2.0 when $\varepsilon/kT = \ln2$, i.e. $T = 120/0.693 = 173$ K.)

**The high-T limit.** At very high T the attraction is tiny compared with $kT$, so $g \approx 1$ everywhere outside the core and $\approx 0$ inside: almost a **step**. That "hard-sphere" picture is the rough g(r) used to derive the van der Waals equation (§12).

---

<a name="7"></a>

# 7. The potential of mean force w(r)

**The problem.** For a dilute gas, $g = e^{-\beta u}$, which turned around reads $u = -kT\ln g$: the pair energy can be read straight off g(r). In a liquid this fails: g(r) has second and third peaks that the pair potential knows nothing about. They come from the crowd. Is there an **effective** pair energy that gives the liquid's g(r) through a Boltzmann factor, as $u$ did for the gas?

## 7.1 Definition

Copy the dilute-gas relation, but use it at **any** density:

$$\boxed{w(r)\equiv-kT\ln g(r)\qquad\Longleftrightarrow\qquad g(r)=e^{-\beta w(r)}}$$

This is exact by definition: $w$ is whatever energy makes the Boltzmann factor reproduce the true g(r).

- **Dilute gas:** $g = e^{-\beta u}$, so $w = u$.
- **Liquid:** take $-kT\ln$ of §6.3's exact result:

$$w(r)=u(r)\;\underbrace{-\,kT\ln\frac{I(r)}{I(\infty)}}_{\text{the crowd's contribution}}$$

**w = the bare pair energy + the average effect of all the other particles.**

## 7.2 Why "mean force"

Two symbols: $\nabla_2$ is the derivative with respect to particle 2's position ("how does it change if I move particle 2 a little?"); $\mathbf F_2 = -\nabla_2U$ is the **total** force on particle 2 from **all** others (particle 1 and particles 3 to N).

From §5, with 1 and 2 fixed, $g = \text{const}\times\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N$, so $\ln g = \text{const} + \ln\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N$. Take $-\nabla_2$ of $w = -kT\ln g$:

$$-\nabla_2w=kT\,\nabla_2\ln\!\int e^{-\beta U}d\mathbf r_3\cdots d\mathbf r_N=kT\,\frac{\int(-\beta\nabla_2U)\,e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N}{\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N}$$

$kT$ and $\beta$ cancel, and $-\nabla_2U = \mathbf F_2$:

$$\boxed{-\nabla_2w=\frac{\int\mathbf F_2\,e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N}{\int e^{-\beta U}\,d\mathbf r_3\cdots d\mathbf r_N}=\big\langle\mathbf F_2\big\rangle_{\text{1 and 2 fixed}}}$$

The right side is the force on particle 2 averaged over every arrangement of the others (with Boltzmann weights) while 1 and 2 stay fixed at distance $r$. So **the slope of w is the average (mean) force between the pair, crowd included.** Because it comes from averaging over the crowd's arrangements, $w(r)$ is a **free energy**, not a bare energy, and it changes with T and ρ. It is the same kind of object that umbrella sampling computes along a collective variable; here the collective variable is the distance between two particles.

## 7.3 Numbers: liquid argon at 85 K

$kT$ corresponds to 85 K; $\varepsilon/k = 120$ K, so $u/kT = (120/85)\times u/\varepsilon$. The g values are illustrative values typical of liquid argon.

| $r$ (Å) | $g(r)$ | $w/kT = -\ln g$ | $u/kT$ (bare pair) | What the crowd does |
|---|---|---|---|---|
| 3.0 | ≈ 0 | very large | +13.4 | nothing: overlap is forbidden either way |
| 3.7 | 2.9 | −1.06 | −1.35 | well slightly shallower than $u$ |
| 5.3 | 0.6 | **+0.51** | −0.37 | $u$ attractive, but $w$ is a **barrier** |
| 7.0 | 1.25 | **−0.22** | −0.07 | a second well, 3× deeper than $u$ |
| 10 | 1.0 | 0 | −0.01 | crowd effect gone |

![u(r) and w(r) = −kT ln g(r) for liquid argon at 85 K, in units of kT](figures/fig25_pmf_vs_pair_potential.png)

**The takeaway.** At 5.3 Å the bare $u$ is still slightly **attractive**, yet $w$ has a **barrier**: two atoms at that distance get in the way of the first-shell neighbours packed between them, so on average they are pushed either in or out. The second well near 7 Å comes almost entirely from packing, not from $u$. **$u$ describes two atoms alone; $w$ describes two atoms inside the liquid.** In energy units: $kT = RT = 8.314\times85 = 0.707$ kJ/mol, so the barrier is $0.51\times0.707 = 0.36$ kJ/mol. Wherever $g = 1$, $w = 0$: the pair is found exactly as often as when far apart, so it has no net free-energy preference for that distance.

---

<a name="8"></a>

# 8. The energy of a liquid from g(r)

**Goal:** the average total energy $E$ of a liquid. In principle

$$E=\langle K\rangle+\langle U\rangle,\qquad\langle U\rangle=\int U(\mathbf r^N)\,P(\mathbf r^N)\,d\mathbf r^N$$

($\langle K\rangle$ = average kinetic energy, $\langle U\rangle$ = average potential energy), which is a 3N-dimensional integral. If the energy is a sum of **pair** energies, g(r) alone is enough.

**A picture.** To get the total "friendship energy" at a party, you do not need everyone's position: only **how many pairs** stand at each distance × **the energy per pair** at that distance, summed over distances. g(r) supplies the number of pairs at each distance.

![Where one atom's potential energy comes from: the first shell, the gap, the far shells](figures/fig26_energy_shells.png)

## 8.1 Derivation (counting route)

**Step 1: kinetic part.** Each atom has 3 directions of motion, each worth $\tfrac12kT$ on average (the $\tfrac32kT$ per atom of the ideal gas in Topic 2):

$$\langle K\rangle=\tfrac32NkT$$

It does not depend on the interactions at all.

**Step 2: pairwise additivity** (§6.3): $U = \sum_{i\lt j}u(r_{ij})$.

**Step 3: one atom with one shell.** Sitting on one atom, the average number of others in a shell at $r$ of thickness $dr$ is $\rho\,g(r)\,4\pi r^2\,dr$ (§5.7), each with pair energy $u(r)$:

$$dU_{\text{one shell}}=\underbrace{u(r)}_{\text{energy per pair}}\times\underbrace{\rho\,g(r)\,4\pi r^2\,dr}_{\text{atoms in the shell}}$$

**Step 4: one atom with all the others** (add all shells):

$$U_{\text{one atom}}=\int_0^\infty u(r)\,\rho\,g(r)\,4\pi r^2\,dr$$

**Step 5: all N atoms, no double counting.** Multiplying by $N$ counts every pair **twice** (once from $i$, once from $j$), so divide by 2:

$$\langle U\rangle=\frac N2\,\rho\int_0^\infty u(r)\,g(r)\,4\pi r^2\,dr$$

**The energy equation:**

$$\boxed{E=\tfrac32NkT+\frac{N\rho}{2}\int_0^\infty u(r)\,g(r)\,4\pi r^2\,dr}\qquad\text{per atom:}\qquad\frac EN=\tfrac32kT+2\pi\rho\int_0^\infty u(r)\,g(r)\,r^2\,dr$$

| Factor | Meaning |
|---|---|
| $N$ | every atom takes a turn as the centre |
| $\tfrac12$ | every pair would otherwise be counted twice |
| $\rho\,g(r)\,4\pi r^2\,dr$ | number of atoms in the shell at $r$ |
| $u(r)$ | energy of each of those pairs |

**Check:** an ideal gas ($u = 0$) gives $E = \tfrac32NkT$ ✓.

**Quick estimate.** Liquid argon has about 12 first-shell neighbours at roughly $u \approx -\varepsilon$. Ignoring all other shells, $\langle U\rangle/N \approx \tfrac12\times12\times(-\varepsilon) = -6\varepsilon = -6.0$ kJ/mol. Not $-12\varepsilon$: each pair energy is **shared** by two atoms.

## 8.2 The same result from the §5 chain (formal route)

This is where the $N(N-1)$ of §5.4 pays off. The $N(N-1)/2$ pairs are all identical, so each contributes the same average:

$$\langle U\rangle=\frac{N(N-1)}{2}\int\!\!\int u(r_{12})\,P^{(2)}(\mathbf r_1,\mathbf r_2)\,d\mathbf r_1\,d\mathbf r_2=\frac12\int\!\!\int u(r_{12})\,\rho^{(2)}(\mathbf r_1,\mathbf r_2)\,d\mathbf r_1\,d\mathbf r_2$$

With $\rho^{(2)} = \rho^2g(r_{12})$, the integral over $\mathbf r_1$ gives $V$ and the integral over the separation gives $\int4\pi r^2\,dr$:

$$\langle U\rangle=\frac12\,\rho^2V\int_0^\infty u(r)\,g(r)\,4\pi r^2\,dr=\frac{N\rho}{2}\int_0^\infty u(r)\,g(r)\,4\pi r^2\,dr\qquad(\rho V=N)\ \checkmark$$

**A rule worth keeping** (used again in §9): for **any** pair quantity $f(r)$,

$$\Big\langle\sum_{i\lt j}f(r_{ij})\Big\rangle=\frac N2\,\rho\int_0^\infty f(r)\,g(r)\,4\pi r^2\,dr$$

($N$ centres × ½ for double counting × the number in each shell × $f$.)

## 8.3 The integral with real numbers: liquid argon

**As a sum over bins.** With $n_k = \rho\,g(r_k)\,4\pi r_k^2\,\Delta r$ the count in bin $k$ (§4):

$$\frac{\langle U\rangle}{N}=\frac12\int_0^\infty u(r)\,\rho\,g(r)\,4\pi r^2\,dr\;\approx\;\frac12\sum_k u(r_k)\,n_k$$

"Half of (number in each shell × energy per pair), added up." Same illustrative argon bins as §4.1 ($\rho = 0.021$ Å⁻³, $\Delta r = 0.25$ Å, Lennard-Jones $\sigma = 3.4$ Å):

| Bin centre (Å) | $g$ | $n$ (atoms) | $u/\varepsilon$ | $\tfrac12nu$ ($\varepsilon$) | Running total ($\varepsilon$) |
|---|---|---|---|---|---|
| 3.125 | 0.05 | 0.03 | +4.37 | +0.07 | +0.07 |
| 3.375 | 1.30 | 0.98 | +0.19 | +0.09 | +0.16 |
| 3.625 | 2.90 | 2.51 | −0.87 | −1.09 | −0.93 |
| 3.875 | 2.40 | 2.38 | −0.99 | −1.18 | −2.11 |
| 4.125 | 1.60 | 1.80 | −0.86 | −0.77 | −2.88 |
| 4.375 | 1.05 | 1.33 | −0.69 | −0.46 | −3.34 |
| 4.625 | 0.78 | 1.10 | −0.53 | −0.29 | −3.63 |
| 4.875 | 0.66 | 1.04 | −0.41 | −0.21 | −3.84 |
| 5.125 | 0.62 | 1.07 | −0.31 | −0.17 | **−4.01** |

**Beyond the first shell** ($r > r_c = 5.25$ Å), set $g \approx 1$; for Lennard-Jones the integral is then exact, using $\int_{r_c}^\infty r^{-10}dr = \frac{1}{9r_c^9}$ and $\int_{r_c}^\infty r^{-4}dr = \frac{1}{3r_c^3}$:

$$\frac{\langle U\rangle_{\text{tail}}}{N}=2\pi\rho\int_{r_c}^{\infty}u(r)\,r^2\,dr=2\pi\rho\cdot4\varepsilon\left[\frac{\sigma^{12}}{9r_c^{9}}-\frac{\sigma^{6}}{3r_c^{3}}\right]=0.1319\ \text{Å}^{-3}\times4\varepsilon\times[0.0875-3.559]\ \text{Å}^3=-1.83\,\varepsilon$$

![Energy per bin: teal = attractive first-shell bins, coral = the two slightly repulsive closest bins, grey = everything beyond 5.25 Å](figures/fig27_energy_by_bin.png)

| Part | $\langle U\rangle/N$ |
|---|---|
| First shell ($r < 5.25$ Å) | $-4.01\,\varepsilon$ (69 %) |
| Beyond ($g \approx 1$) | $-1.83\,\varepsilon$ (31 %) |
| **Total** | $\mathbf{-5.84\,\varepsilon = -5.83}$ **kJ/mol** |

Adding $\tfrac32RT = 1.06$ kJ/mol at 85 K gives $E/N = -4.77$ kJ/mol (measured from separated atoms at rest).

**Does it match experiment?** The enthalpy of vaporisation of argon at its normal boiling point (87.3 K) is 6.43 kJ/mol (CRC handbook). Subtracting $RT = 0.73$ kJ/mol turns enthalpy into energy: about 5.70 kJ/mol is needed to pull the atoms apart, so the liquid's potential energy is about $-5.7$ kJ/mol. Our $-5.83$ is within about 2 %. Partly lucky: the g values are illustrative, Lennard-Jones is only an approximate model of argon, and the small non-ideality of the vapour was ignored.

## 8.4 Lessons from the numbers

1. **The first shell gives $-4.0\varepsilon$, not the rough $-6\varepsilon$.** Its 12 atoms are spread from 3.3 to 5.25 Å, mostly where $u$ is weaker than $-\varepsilon$; the closest ones (3.1–3.5 Å) even contribute a little repulsive energy.
2. **The far shells give almost a third.** $u$ is small out there, but the shells are huge ($r^2$ grows), so they hold many atoms. Many atoms × a small energy is not small.
3. **This is the MD "tail correction".** A simulation cuts $u$ off at $r_c$ and ignores everything beyond; the formula above puts it back (LAMMPS `pair_modify tail yes`). Stopping the sum at 4.5 Å with no tail gives $-3.34\varepsilon$, only 57 % of the total. Even a typical cutoff of $2.5\sigma = 8.5$ Å misses $-0.44\varepsilon$, about 7.6 % (taking $g\approx1$ beyond it).

---

<a name="9"></a>

# 9. The pressure of a liquid from g(r)

**Goal:** the pressure, which with §8 gives an equation of state $P(\rho, T)$ for any liquid whose g(r) is known.

**A picture.** A crowd in a room: people **moving** bump into the walls (the ideal-gas pressure $\rho kT$); people **shoving** each other push the crowd outward (more pressure); people **holding hands** pull it inward (less pressure). g(r) tells us how many pairs are at each distance, hence the size of the correction.

![Kinetic part: atoms carry momentum to the wall. Interaction part: close pairs push apart (raise P), pairs in the well pull together (lower P)](figures/fig28_pressure_two_parts.png)

## 9.1 Symbols

- $\mathbf F_i$: the **total** force on atom $i$ (from the walls and from the other atoms).
- $u'(r) = du/dr$: slope of the pair potential. The force between a pair is $-u'(r)$ along the line joining them: positive (push apart) where $u'<0$, negative (pull together) where $u'>0$.

## 9.2 Step 1: the virial theorem

Define $G=\sum_i\mathbf r_i\cdot\mathbf p_i$ and differentiate, using $d\mathbf r_i/dt = \mathbf p_i/m$ and $d\mathbf p_i/dt = \mathbf F_i$ (Newton, Topic 1):

$$\frac{dG}{dt}=\sum_i\frac{\mathbf p_i}{m}\cdot\mathbf p_i+\sum_i\mathbf r_i\cdot\mathbf F_i=2K+\sum_i\mathbf r_i\cdot\mathbf F_i$$

In equilibrium the atoms stay in the box, so $G$ wanders but never runs away; its average rate of change is zero:

$$2\langle K\rangle+\Big\langle\sum_i\mathbf r_i\cdot\mathbf F_i\Big\rangle=0$$

## 9.3 Step 2: split the forces into walls and atoms

**Walls.** Cubic box of side $L$, one corner at the origin. The wall at $x = L$ pushes the atoms inward with total force $PL^2$ at position $x = L$: its $\mathbf r\cdot\mathbf F$ is $L\times(-PL^2) = -PV$. The same for the walls at $y = L$ and $z = L$; the walls at $x, y, z = 0$ give zero (coordinate 0). In total

$$\Big\langle\sum_i\mathbf r_i\cdot\mathbf F_i^{\text{wall}}\Big\rangle=-3PV$$

**Atoms.** Group the forces in pairs. The force on $i$ from $j$ is equal and opposite to the force on $j$ from $i$, so each pair gives $(\mathbf r_i-\mathbf r_j)\cdot\mathbf F_{ij}$; for a force along the line between them that is $r\times(-u'(r))$:

$$\sum_i\mathbf r_i\cdot\mathbf F_i^{\text{atoms}}=-\sum_{i\lt j}r_{ij}\,u'(r_{ij})$$

**Put both into Step 1** with $\langle K\rangle = \tfrac32NkT$ and solve for $P$:

$$2\cdot\tfrac32NkT-3PV-\Big\langle\sum_{i\lt j}r_{ij}u'(r_{ij})\Big\rangle=0\qquad\Longrightarrow\qquad PV=NkT-\frac13\Big\langle\sum_{i\lt j}r_{ij}\,u'(r_{ij})\Big\rangle$$

## 9.4 Step 3: count the pairs with g(r)

Use the rule of §8.2 with $f(r) = r\,u'(r)$:

$$PV=NkT-\frac13\cdot\frac N2\,\rho\int_0^\infty r\,u'(r)\,g(r)\,4\pi r^2\,dr$$

Divide by $V$ ($N/V = \rho$):

$$\boxed{P=\rho kT-\frac{2\pi\rho^2}{3}\int_0^\infty r^3\,u'(r)\,g(r)\,dr}$$

This is the **pressure (virial) equation**.

| Region | Sign of $u'$ | Effect on $P$ |
|---|---|---|
| Repulsive wall ($r < r_{\min}$) | $u' < 0$ | $-r^3u'g > 0$: **P goes up** |
| Attractive well and tail ($r > r_{\min}$) | $u' > 0$ | negative: **P goes down** |
| No interaction | $u' = 0$ | $P = \rho kT$, the ideal gas ✓ |

The pressure of a liquid is a **contest between repulsion and attraction**, each distance weighted by how many pairs sit there ($g$) and by $r^3$. A **hard-sphere** fluid (only repulsion at contact, no attraction) therefore always has a **higher** pressure than an ideal gas at the same $\rho$ and $T$.

**Link to MD:** this is how LAMMPS computes pressure: the kinetic part plus the pair virial $\sum\mathbf r_{ij}\cdot\mathbf F_{ij}$ over pairs within the cutoff, evaluated directly in each frame (the bracket of §9.3) rather than through a binned g(r).

## 9.5 The pressure equation with real numbers

Same illustrative argon bins ($\rho = 0.021$ Å⁻³, $T = 85$ K, $\Delta r = 0.25$ Å), $g \approx 1$ beyond 5.25 Å, and

$$u'(r)=4\varepsilon\left[-\frac{12\sigma^{12}}{r^{13}}+\frac{6\sigma^{6}}{r^{7}}\right]$$

Unit conversion: $\varepsilon/\text{Å}^3 = (120\ \text{K}\times k)/(10^{-30}\ \text{m}^3) = 16{,}568$ bar. Per bin, $\Delta P_k = -\frac{2\pi\rho^2}{3}\,r_k^3\,u'(r_k)\,g(r_k)\,\Delta r$ with $\frac{2\pi\rho^2}{3} = 9.24\times10^{-4}$ Å⁻⁶. Beyond $r_c$ with $g = 1$: $\int_{r_c}^\infty r^3u'\,dr = 4\varepsilon\big[-\tfrac43\sigma^{12}/r_c^{9}+2\sigma^6/r_c^3\big] = 81.2\,\varepsilon$ Å³.

| Bin centre (Å) | $g$ | $u'$ (ε/Å) | $\Delta P$ (bar) |
|---|---|---|---|
| 3.125 | 0.05 | −29.5 | +172 |
| 3.375 | 1.30 | −8.11 | **+1550** |
| 3.625 | 2.90 | −1.63 | +861 |
| 3.875 | 2.40 | +0.25 | −132 |
| 4.125 | 1.60 | +0.68 | −292 |
| 4.375 | 1.05 | +0.68 | −227 |
| 4.625 | 0.78 | +0.56 | −166 |
| 4.875 | 0.66 | +0.44 | −128 |
| 5.125 | 0.62 | +0.33 | −106 |
| beyond 5.25 ($g = 1$) | | | −1243 |
| ideal part $\rho kT$ | | | +246 |

![Pressure budget: +246 (ideal) +2584 (repulsion) −1050 −1243 (attraction) = +537 bar](figures/fig29_pressure_budget.png)

**The big lesson: the result is a small difference of big numbers.** At its normal boiling point (87.3 K) liquid argon is at 1 atm ≈ 1 bar, by definition. Our sum gives **+537 bar**. The formula is right; the two big parts are about +2800 bar (ideal + repulsion) and −2300 bar (attraction), and the real answer is the tiny difference. Any small error in g shows up hugely in P.

**How sensitive?** Change one g value, the 3.375 Å bin, from 1.30 to 1.20:

- **Pressure** changes by **−119 bar**, half the whole ideal-gas part.
- **Energy** (§8) changes by only $-0.007\varepsilon$, **0.12 %**.

The pressure equation weights g by $u'$, the **slope** of $u$, which is huge on the steep repulsive wall (−8 to −30 ε/Å at 3.1–3.4 Å), and by $r^3$; the energy equation weights g by $u$ itself, which is gentle there. The single biggest bin is 3.375 Å: steep wall and g already 1.3.

**In practice:**

1. To get P from a g(r) you need very fine bins and an accurate core edge; 0.25 Å bins are not nearly good enough.
2. That is why MD codes compute pressure from the virial in each frame, not from a binned g(r).
3. It is also why instantaneous MD pressure jumps by hundreds of bar from step to step in a small liquid system, even when the average is about 1 bar. That is normal; average over a long run.

---

<a name="10"></a>

# 10. Summary: the chain, master formulas, common slips

## 10.1 The story in eight lines

1. A liquid has structure but no lattice; g(r) = how crowded it is at distance $r$ from a particle, compared with random (§1).
2. Measure it by counting neighbours in shells, averaged over every particle as centre and every frame (§2).
3. Core $g = 0$, first peak, first minimum, damped shells, $g\to1$: short-range order (§3). Counting up to the first minimum gives $N_c \approx 12$ for argon (§4).
4. From NVT: $P = e^{-\beta U}/Z_N$ → integrate out all but two → $\times N(N-1)$ → $\div\rho^2$ → uniform and isotropic → g(r), identical to the counting definition (§5).
5. Dilute gas: $g = e^{-\beta u}$; in general $g = e^{-\beta u}\times I(r)/I(\infty)$, the crowd factor (§6).
6. $w = -kT\ln g$ is the potential of mean force: bare pair energy + crowd; its slope is the mean force (§7).
7. Energy: $E = \tfrac32NkT + \tfrac{N\rho}{2}\int u\,g\,4\pi r^2dr$ (§8).
8. Pressure: $P = \rho kT - \tfrac{2\pi\rho^2}{3}\int r^3u'g\,dr$, a small difference of large numbers (§9).

## 10.2 Master formula table

| What | Formula | Section |
|---|---|---|
| Shell volume | $V_{\text{shell}} = \tfrac43\pi[(r+\Delta r)^3-r^3] \approx 4\pi r^2\Delta r$ | §2.1 |
| Counting definition | $g(r) = n(r)/(\rho\,4\pi r^2\Delta r)$ | §2.2 |
| MD histogram | $g(r_k) = H_k/(N\,M\,\rho\,V_{\text{shell},k})$ | §2.7, §5.8 |
| Local density | $\rho\,g(r)$ | §4, §5.7 |
| Coordination number | $N_c = \int_0^{r_{\min}^{(g)}}\rho\,g\,4\pi r^2dr$ | §4 |
| Configurational probability | $P(\mathbf r^N) = e^{-\beta U}/Z_N$ | §5.2 |
| Labelled pair | $P^{(2)} = \int P\,d\mathbf r_3\cdots d\mathbf r_N$ | §5.3 |
| Pair density | $\rho^{(2)} = N(N-1)P^{(2)}$, ideal: $\rho^2(1-1/N)$ | §5.4–5.5 |
| Pair correlation | $g^{(2)} = \rho^{(2)}/\rho^2 \to g(r)$ | §5.5–5.6 |
| Ensemble form | $g(r) = \frac{1}{\rho N4\pi r^2}\langle\sum_i\sum_{j\ne i}\delta(r-r_{ij})\rangle$ | §5.8 |
| Normalisation | $\int_0^\infty\rho\,g\,4\pi r^2dr = N-1$ | §5.9 |
| Exact split | $g = e^{-\beta u}\,I(r)/I(\infty)$ | §6.3 |
| Dilute gas | $g = e^{-\beta u}$, peak $e^{\varepsilon/kT}$ | §6.2, §6.5 |
| Potential of mean force | $w = -kT\ln g$, $-\nabla_2w = \langle\mathbf F_2\rangle$ | §7 |
| Pair-sum rule | $\langle\sum_{i\lt j}f(r_{ij})\rangle = \tfrac N2\rho\int f\,g\,4\pi r^2dr$ | §8.2 |
| Energy equation | $E/N = \tfrac32kT + 2\pi\rho\int u\,g\,r^2dr$ | §8.1 |
| LJ energy tail ($g=1$) | $2\pi\rho\cdot4\varepsilon[\sigma^{12}/(9r_c^9)-\sigma^6/(3r_c^3)]$ | §8.3 |
| Virial theorem | $PV = NkT - \tfrac13\langle\sum_{i\lt j}r_{ij}u'(r_{ij})\rangle$ | §9.3 |
| Pressure equation | $P = \rho kT - \tfrac{2\pi\rho^2}{3}\int r^3u'g\,dr$ | §9.4 |

## 10.3 Common slips

- **Dividing by $4\pi r^2\Delta r$ at $r = 0$.** Use bin midpoints or the exact shell volume (§2.6).
- **Forgetting the 2** when looping over pairs $i<j$ in an RDF code, or the **½** in the energy (each pair belongs to two atoms).
- **Going past $L/2$** in a periodic box (§2.7).
- **Averaging across different r.** Each bin is averaged on its own (§2.6).
- **Using one ρ in NPT.** Divide each frame by its own density (§2.6).
- **Treating per-frame jumps as a changing g(r).** They are noise around one equilibrium function; a steady **drift** means the system is not equilibrated (§2.6).
- **Reading the first peak as extra particles.** They are particles moved out of the core (§4).
- **Mixing up $P^{(2)}$ and $\rho^{(2)}$.** Labelled pair vs any pair; they differ by $N(N-1)$ (§5.4).
- **Thinking integrating out removes the other particles' effect.** Only their positions are dropped; they still act through $U$ (§5.3, §6.3).
- **Treating $w(r)$ as a bare energy.** It is a free energy that changes with T and ρ (§7.2).
- **Forgetting the tail.** Far shells hold many atoms; a cutoff without a tail correction leaves the energy too high (§8.4).
- **Expecting pressure from a coarse g(r).** P is a small difference of large numbers and is very sensitive to the core edge (§9.5).

---

<a name="11"></a>

# 11. Practice problems with answers

Argon data where needed: $\rho = 0.021$ Å⁻³, $\varepsilon/k = 120$ K ($\varepsilon = 1.0$ kJ/mol), $\sigma = 3.4$ Å.

**1.** For a liquid of atoms of diameter σ, what value should g(r) have for $r \ll \sigma$, and what should it approach as $r\to\infty$? Why?

<details><summary>Answer</summary>

$g = 0$ for $r\ll\sigma$ (atoms cannot overlap); $g\to1$ as $r\to\infty$ (far away the chosen atom has no influence, so the surroundings look random at density ρ).
</details>

**2.** In liquid argon the shell 5.0–5.1 Å holds 0.57 atoms on average. Find g there. Core, first shell or gap?

<details><summary>Answer</summary>

$V_{\text{shell}} = \tfrac43\pi(5.1^3-5.0^3) = 32.05$ Å³, random count $0.021\times32.05 = 0.673$, $g = 0.57/0.673 = 0.85$: below 1, the gap after the first shell.
</details>

**3.** 5 particles, 2 frames, counts in one shell: frame 1: 1, 0, 1, 0, 0; frame 2: 0, 2, 1, 1, 0. Find n. Are the row sums even?

<details><summary>Answer</summary>

$n = (2+4)/(5\times2) = 0.6$ (the same as the mean of the frame averages 0.4 and 0.8). Row sums 2 and 4: even, as every pair is seen twice.
</details>

**4.** 500 argon atoms, 200 frames. (a) How many looks go into each bin? (b) If the 3.7–3.8 Å bin collects $H = 110{,}000$, what is n? (c) With 5 atoms and 20 frames, what do you divide by?

<details><summary>Answer</summary>

(a) $500\times200 = 100{,}000$. (b) $n = 110{,}000/100{,}000 = 1.10$, as in §2.3. (c) $5\times20 = 100$.
</details>

**5.** $g(3.7\ \text{Å}) = 2.9$ in liquid argon. (a) Local density at 3.7 Å? (b) Atoms in the 3.7–3.8 Å shell (17.67 Å³)? (c) Pair density $\rho^{(2)}$ there, and for an ideal gas?

<details><summary>Answer</summary>

(a) $0.021\times2.9 = 0.061$ Å⁻³. (b) $0.061\times17.67 = 1.08$. (c) $2.9\times0.021^2 = 1.28\times10^{-3}$ Å⁻⁶; ideal $\rho^2 = 4.41\times10^{-4}$ Å⁻⁶.
</details>

**6.** For an ideal gas at argon's liquid density, count neighbours out to 5.25 Å. More or less than the liquid's 12.2? Why?

<details><summary>Answer</summary>

$N_c = 0.021\times\tfrac43\pi\times5.25^3 = 12.7$, slightly more: the ideal gas also has about 3 particles inside 3.25 Å, where the liquid has none. The liquid moves neighbours out of the core into the shell.
</details>

**7.** Two particles, three arrangements with $U = 0,\ -\varepsilon,\ +5\varepsilon$, at $kT = 2\varepsilon$. Weights, Z, probabilities?

<details><summary>Answer</summary>

Weights $1,\ e^{0.5} = 1.65,\ e^{-2.5} = 0.082$; $Z = 2.73$; $P = 0.37,\ 0.60,\ 0.030$. Overlap is 15 times more likely than at $kT = \varepsilon$: the core edge softens at higher T.
</details>

**8.** Five-site example (§5.3): put particle 1 on site 1 and particle 2 on site 3. Weights for particle 3 on sites 2, 4, 5; $P^{(2)}(1,3)$; ratio to random?

<details><summary>Answer</summary>

Site 2 touches both: 4. Site 4 touches particle 2: 2. Site 5 touches nobody: 1. Sum 7, $P^{(2)} = 7/150 = 0.047$, ratio $0.047/0.05 = 0.93$: between side by side (1.33) and far apart (0.67).
</details>

**9.** In the 4-site table (§5.3), find the probability that particle 3 is on site 2, wherever particle 1 is. Row or column?

<details><summary>Answer</summary>

Add along row 2: $2/18 + 0 + 2/18 + 1/18 = 5/18$.
</details>

**10.** Ideal gas, $N = 4$, $V = 20$: number of labelled ways, $P^{(2)}$, $\rho^{(2)}$, and $\rho^{(2)}/\rho^2$.

<details><summary>Answer</summary>

$4\times3 = 12$; $P^{(2)} = (1/20)^2 = 0.0025$; $\rho^{(2)} = 12\times0.0025 = 0.03$; $\rho = 0.2$, $\rho^2 = 0.04$, ratio $0.75 = 1-1/4$.
</details>

**11.** At 4.5 Å in liquid argon, $\rho^{(2)} = 6.6\times10^{-4}$ Å⁻⁶. Find g. More or less common than random?

<details><summary>Answer</summary>

$g = 6.6\times10^{-4}/4.41\times10^{-4} = 1.50$: 50 % more common than random.
</details>

**12.** Why is the right side of $\int\rho g\,4\pi r^2dr$ equal to $N-1$ and not $N$?

<details><summary>Answer</summary>

The centre particle never counts itself ($j\neq i$): adding every shell finds all the **other** particles.
</details>

**13.** Dilute argon at 300 K: at 4.5 Å, $u = -0.6\varepsilon$. Find g. At what T is the peak height exactly 2.0?

<details><summary>Answer</summary>

$g = e^{0.40\times0.6} = e^{0.24} = 1.27$. Peak $e^{\varepsilon/kT} = 2$ → $\varepsilon/kT = \ln2$ → $T = 120/0.693 = 173$ K.
</details>

**14.** (a) In arbitrary units, $e^{-\beta u} = 2$, $I(r) = 6$, $I(\infty) = 4$: find g. (b) Double every $I$: does g change? (c) Liquid argon at 5.3 Å: $u = -0.37\,kT$, crowd factor 0.43: find g.

<details><summary>Answer</summary>

(a) $2\times6/4 = 3$. (b) No: only the ratio $I(r)/I(\infty)$ enters. (c) $e^{0.37}\times0.43 = 0.62$, the g ≈ 0.6 at the first minimum.
</details>

**15.** For $N = 5$ atoms, write out $U_{\text{rest}}$. How many terms, and how many link to atom 1 or 2?

<details><summary>Answer</summary>

10 pairs in total; $u_{12}$ comes out, leaving 9: $u_{13}, u_{14}, u_{15}, u_{23}, u_{24}, u_{25}$ (6 links) and $u_{34}, u_{35}, u_{45}$ (3 among the others).
</details>

**16.** At 85 K, $kT = 0.707$ kJ/mol. (a) w at the first minimum where $g = 0.6$, in kT and kJ/mol? (b) w wherever $g = 1$?

<details><summary>Answer</summary>

(a) $w = -\ln0.6 = +0.51\,kT = 0.36$ kJ/mol, a barrier. (b) $w = 0$: the pair is found exactly as often as when far apart, so it has no net free-energy preference for that distance.
</details>

**17.** 12 first-shell neighbours at about $-\varepsilon$ each, other shells ignored: estimate $\langle U\rangle/N$. Why not $-12\varepsilon$?

<details><summary>Answer</summary>

$\tfrac12\times12\times(-\varepsilon) = -6\varepsilon = -6.0$ kJ/mol. Each pair energy is shared by two atoms; claiming all of it per atom would count every pair twice.
</details>

**18.** Stop the energy sum of §8.3 at 4.5 Å with no tail. What fraction of $-5.84\varepsilon$ is that? What does it say about MD cutoffs?

<details><summary>Answer</summary>

$-3.34\varepsilon$, 57 %. A short cutoff without a tail correction gives an energy far too high; even $2.5\sigma = 8.5$ Å misses about 7.6 %.
</details>

**19.** Hard spheres ($u = \infty$ for $r<\sigma$, 0 beyond): is their pressure higher or lower than an ideal gas at the same ρ and T?

<details><summary>Answer</summary>

Higher. The only interaction is repulsion at contact ($u'<0$), which can only add pressure; there is no attraction to pull it down.
</details>

**20.** In the pressure table of §9.5, which bin contributes most to P, and why does such a narrow region matter so much?

<details><summary>Answer</summary>

3.375 Å (+1550 bar). There $u'$ is still steep (−8.1 ε/Å) while g has already reached 1.3, and $r^3$ multiplies it. The pressure is controlled by the exact shape of the core edge.
</details>

---

<a name="12"></a>

# 12. What comes next

Two more results finish the RDF topic:

- **The compressibility equation.** The third route from g(r) to thermodynamics: the area under $g(r)-1$ gives how easily the liquid compresses. It is derived in the μVT ensemble (Topic 2) from the fluctuations of N.
- **The van der Waals equation from g(r).** Put a very rough g(r), 0 inside the core and 1 outside (the high-T step of §6.5), into the energy and pressure equations: the van der Waals equation comes out, with its $a$ (attraction) and $b$ (excluded volume).

After that, the course moves on to **time correlation functions** (autocorrelation, Green–Kubo).

---

*Sources for the experimental check in §8.3: enthalpy of vaporisation of argon, 6.43 kJ/mol at the normal boiling point (CRC Handbook of Chemistry and Physics, as listed at* [chemeurope: heats of vaporization of the elements](https://www.chemeurope.com/en/encyclopedia/Heats_of_vaporization_of_the_elements_%28data_page%29.html)*); normal boiling point 87.3 K (*[WebElements: argon](https://winter.group.shef.ac.uk/webelements/argon/thermochemistry.html)*). All other numbers in this file are worked from the illustrative argon values stated in §0.*
