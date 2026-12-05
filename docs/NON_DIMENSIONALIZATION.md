# Non-dimensionalization of the sws2D Simulation

Every quantity in the code is dimensionless: it's a physical value divided by a reference scale. This file explains which reference scale each quantity uses and how to convert results back to physical units. A tilde (`~`) marks a dimensionless quantity.

---

## 1. Physical fiber properties (inputs)

| Symbol | Meaning |
|---|---|
| `E` | Young's modulus of the fiber material |
| `A` | Fiber cross-sectional area (`A = π r²` for a round fiber of radius `r`) |
| `I` | Second moment of area of the fiber section (`I = π r⁴ / 4`) |
| `ρ_m` | Material density (mass per volume) |
| `c_bar = sqrt(E/ρ_m)` | Bar wave speed: the speed of a stretching wave along a single fiber |

These describe the real fiber and do not change between simulations.

---

## 2. The three reference scales

Every quantity is scaled using three reference values: length, mass and time.

### Length: `L_c`
All lengths and positions are measured in units of `L_c`:

```
x~ = x / L_c
```

### Mass: `m_c = ρ_m · A · L_c`
The reference mass is the mass of one `L_c` length of fiber. As a result, the fiber's dimensionless mass per unit length is exactly 1:

```
ρ~ = (ρ_m · A) / (m_c / L_c) = 1          ->  rho = 1 in configs/default.py
```

### Time: `T_c`
`T_c` is the free choice in this scheme, set through the dimensionless stretching stiffness `Ks`:

```
Ks = E·A·T_c² / (m_c · L_c)    ⇔    T_c = sqrt(Ks) · L_c / c_bar
```

This means `Ks` doesn't describe the fiber's material. It sets the time unit: a larger `Ks` means a larger `T_c`. Simulations with different `Ks` represent the same physical fiber, observed on a different time scale.

```
t~ = t / T_c
```

---

## 3. Derived reference scales

Every other reference scale is built from `L_c`, `m_c` and `T_c`:

| Quantity | Reference scale |
|---|---|
| Velocity | `V_c = L_c / T_c` |
| Acceleration | `L_c / T_c²` |
| Force | `F_c = m_c · L_c / T_c²` |
| Force per unit length | `F_c / L_c` |
| Frequency | `1 / T_c` |
| Energy | `F_c · L_c` |

---

## 4. Code parameters and their meaning

### Geometry (scaled by `L_c`)

| Code variable | Meaning | Physical value |
|---|---|---|
| `L`, `W` | Sample length (y) and width (x) | `L · L_c`, `W · L_c` |
| `Domain` | Size of the deposition region | `Domain · L_c` |
| `l0` | Fiber length before clipping | `l0 · L_c` |
| `dr` | Node spacing along a fiber (discretization) | `dr · L_c` |
| `Lfib` | Total deposited fiber length | `Lfib · L_c` |
| `Lfib / Domain²` | Fiber length per area (network density) | `(Lfib / Domain²) / L_c` |

### Time (scaled by `T_c`)

| Code variable | Meaning | Physical value |
|---|---|---|
| `dt` | Time step | `dt · T_c` |
| `T` | Period of the ARF (acoustic radiation force) excitation | `T · T_c` |
| `fcycle · T` | Duration of the push | `fcycle · T · T_c` |
| `Nt · dt` | Total simulated time | `Nt · dt · T_c` |
| Excitation frequency | `1/T` | `1 / (T · T_c)` |

### Mass

| Code variable | Meaning | Value |
|---|---|---|
| `rho` | Fiber mass per unit length | `1` (by the choice of `m_c`) |
| Node mass | `rho · nodeLengths`, i.e. the length of fiber the node represents | `≈ dr` in dimensionless units |

### Stiffness and forces (scaled by `F_c`)

| Code variable | Meaning | Relation to physical properties |
|---|---|---|
| `ks` | Axial stiffness: force per unit strain (`EA`) | `ks = E·A / F_c` (this is `Ks`) |
| `kc` | Crosslink spring stiffness: force per unit length (links have zero rest length) | `kc = k_link · L_c / F_c` |
| `kb` | Bending rigidity `EI`. Each discrete hinge, with energy `k_hinge·(1 − cos θ)`, uses `k_hinge = kb / ℓ~_hinge` | `kb = E·I / (F_c · L_c²)` |
| `f0` | ARF amplitude, force per unit fiber length | `f0 = f_ARF / (F_c / L_c)` |
| `epm` | FENE maximum strain | already dimensionless |

Notes:
- `ks`, `kc` and `kb` are all proportional to `T_c²`, so they all scale with `Ks`. With the fiber properties fixed, `kb / ks = I / (A · L_c²)`.
- The per-hinge constant `kb / ℓ~_hinge` depends on `dr`, because each hinge represents the bending stiffness of a fiber piece of length `ℓ~_hinge`. The code computes it from each hinge's rest length, so `kb` itself stays fixed as resolution changes.

### Damping

| Code variable | Meaning | Relation to physical properties |
|---|---|---|
| `drag` | Damping rate (applied as an acceleration `−drag · v`) | `drag = γ · T_c / (ρ_m · A)`, where `γ` is the physical drag per unit length per unit velocity |

`drag` is proportional to `T_c`, so it scales with `sqrt(Ks)`, not `Ks`.

---

## 5. The equation of motion being solved

For each node `i`, with dimensionless mass `m~_i = rho · ℓ~_i`:

```
dv~_i/dt~ = −drag · v~_i + (1 / m~_i) · ( F~_stretch + F~_bend + F~_crosslink + F~_ARF )
dx~_i/dt~ = v~_i
```

Every term is dimensionless. Because `ρ~ = 1`, the dimensionless bar wave speed is `sqrt(Ks)`.

---

## 6. Converting results back to physical units

| Result from simulation | Physical value |
|---|---|
| Position / displacement `x~` | `x~ · L_c` |
| Time `t~` | `t~ · T_c` |
| Velocity `v~` | `v~ · L_c / T_c` |
| Shear wave speed `c~_s` (slope of position vs. arrival time) | `c_s = c~_s · L_c / T_c` |
| Excitation frequency | `f = 1 / (T · T_c)` |
| Wavelength `λ~ ≈ c~_s · T` | `λ~ · L_c` |
| Force on a node | `F~ · F_c` |

**Sanity check:** substituting `T_c = sqrt(Ks) · L_c / c_bar` gives

```
c_s = (c~_s / sqrt(Ks)) · c_bar
```

so the physical shear wave speed only depends on the ratio `c~_s / sqrt(Ks)`. That ratio should be well below 1, since a network can't carry a shear wave faster than a single fiber carries a stretching wave. For the same network and physical fiber, it should also come out the same for every `Ks`.

---

## 7. What has to stay fixed for results to be comparable

- **Across `dr` (mesh convergence):** `rho`, `ks`, `kc`, `drag`, `kb` (the bending rigidity), `f0` as a per-length load, and the network itself (fibers and crosslinks).
- **Across `Ks` (time scale):** the physical fiber (`E`, `A`, `I`, `ρ_m`). `ks`, `kc`, `kb` and `f0` scale with `Ks`; `drag` scales with `sqrt(Ks)`; `rho` stays at 1.
- **Physical excitation frequency:** fixed by `T · T_c`. If `Ks` changes, `T` must change by `1/sqrt(Ks)` to keep the same physical frequency.

---

## 8. Characteristic values used in this study

These values supersede the ones in `Transmitting_frequency_and_time_period__derivation_ June11th_2024.pdf`, which used `L_c = 300 nm` and `ρ = 2000 kg/m³`.

### 8.1 Physical inputs and reference scales

| Quantity | Formula | Value |
|---|---|---|
| Reference length `L_c` (length of a collagen fibril) | chosen | 100 µm = 1.0 × 10⁻⁴ m |
| Fibril density `ρ_m` | chosen | 1300 kg/m³ |
| Fibril diameter `d` | chosen | 0.4 µm |
| Young's modulus `E` | chosen | 5 × 10⁹ Pa |
| Cross-section area `A` | `π (d/2)²` | 1.256 × 10⁻¹³ m² |
| Second moment of area `I` | `π d⁴ / 64` | 1.256 × 10⁻²⁷ m⁴ |
| Reference volume `ΔV` | `A · L_c` | 1.256 × 10⁻¹⁷ m³ |
| Reference mass `m_c` | `ρ_m · A · L_c` | 1.633 × 10⁻¹⁴ kg |
| Bar wave speed `c_bar` | `sqrt(E / ρ_m)` | 1961 m/s |
| Time unit at `Ks = 1`, `T_0` | `L_c / c_bar` | 5.10 × 10⁻⁸ s |
| Reference time `T_c` | `sqrt(Ks) · T_0` | depends on `Ks` (see 8.2) |
| `Ks` from `T_c` | `E · T_c² / (ρ_m · L_c²)` | `= 3.846 × 10¹⁴ s⁻² · T_c²` |

### 8.2 Frequency sweep (`T = 10` in code, `Ks` varied)

With `T = 10`, `T_c = 1 / (10 · f)` and `Ks = 3.846 × 10¹² Hz² / f²`. You set the frequencies in `configs/default.py` (`frequenciesMHz`), and `simulation/units.py` computes `Ks` from them with this formula.

| Frequency `f` | `Ks` (code) | `T_c` | Velocity scale `L_c/T_c` | Force scale `F_c = m_c L_c / T_c²` | Load-per-length scale `F_c / L_c` |
|---|---|---|---|---|---|
| 0.5 MHz | 15.3846 | 2.00 × 10⁻⁷ s | 500 m/s | 4.08 × 10⁻⁵ N | 0.408 N/m |
| 0.75 MHz | 6.8376 | 1.33 × 10⁻⁷ s | 750 m/s | 9.18 × 10⁻⁵ N | 0.918 N/m |
| 1 MHz | 3.8462 | 1.00 × 10⁻⁷ s | 1000 m/s | 1.63 × 10⁻⁴ N | 1.63 N/m |
| 2 MHz | 0.9615 | 5.00 × 10⁻⁸ s | 2000 m/s | 6.53 × 10⁻⁴ N | 6.53 N/m |

### 8.3 Code values and their physical meaning

Geometry (`× L_c`, independent of `Ks`):

| Code variable | Code value | Physical value |
|---|---|---|
| `L` (sample length, y) | 2.0 | 200 µm |
| `W` (sample width, x) | 1.0 | 100 µm |
| `Domain` (deposition region) | 20 | 2 mm |
| `l0` (fiber length before clipping) | 100 | 10 mm |
| `dr` | 0.0075 / 0.005 / 0.0025 / 0.001 / 0.0005 | 0.75 µm / 0.5 µm / 0.25 µm / 100 nm / 50 nm |
| `drRef` | 0.0075 | 0.75 µm |
| `lmin` (shortest kept fiber) | 0.03 | 3 µm |
| ARF patch radius `patchRadius` | 0.083 | 8.3 µm |
| Sponge thickness `spongeWidth = T·csRatio·sqrt(Ks)` | 0.049 (2 MHz) to 0.196 (0.5 MHz) | 4.9 µm to 19.6 µm (assumes `c_s ≈ 10 m/s`) |
| ARF Gaussian width `arfSigma = patchRadius/2` | 0.042 | 4.2 µm |
| `Lfib / Domain²` (fiber length per area) | 150 | 1.5 µm of fibril per µm²; area coverage `≈ 150 · d/L_c = 0.6` |

Time (`× T_c`, depends on `f`):

| Code variable | Code value | Physical value |
|---|---|---|
| `T` (ARF period) | 10 | `1/f`: 2 µs / 1.33 µs / 1 µs / 0.5 µs |
| `dt` | 1 × 10⁻⁴ | 2 × 10⁻¹¹ s / 1.33 × 10⁻¹¹ s / 1 × 10⁻¹¹ s / 5 × 10⁻¹² s |
| Push duration `fcycle · T` | 50 | 5 cycles: 10 µs / 6.7 µs / 5 µs / 2.5 µs |
| Total simulated time `Nt · dt` | 100 | 20 µs / 13.3 µs / 10 µs / 5 µs |

Mass, stiffness, damping and force:

| Code variable | Code value | Physical meaning |
|---|---|---|
| `rho` | 1 | fibril mass per length `ρ_m · A` = 1.633 × 10⁻¹⁰ kg/m |
| `ks` | `Ks` | axial stiffness `E·A` = 6.28 × 10⁻⁴ N (same physical value for every `f`) |
| `kb` (bending rigidity `EI`) | `Ks · I/(A·L_c²)` = **`1e-6 · Ks`** | `E·I` = 6.28 × 10⁻¹⁸ N·m² |
| Per-hinge bending constant | `kb / ℓ~_hinge` | computed in `constitutiveModel.py` |
| `kc` (crosslink spring) | `Ks / drRef` | `kc · F_c / L_c`, e.g. 838 N/m at 1 MHz |
| `drag` | 0.05 | physical drag per length `γ = drag · ρ_m · A / T_c`; at fixed `drag` this changes with `f` (item 17) |
| `f0` (ARF load per length) | `Ks · 0.0125 / drRef` (`f0Factor = 0.0125`) | `f0 · F_c / L_c`, e.g. 6.41 × 1.63 = 10.5 N/m at 1 MHz |

Notes:
- With these values, `I / (A · L_c²) = d² / (16 · L_c²) = 1 × 10⁻⁶`. So `kb = 1e-6 · ks` is the correct bending rigidity `EI`; the code computes it in `simulation/params.py` as `kbFactor · Ks`, where `kbFactor` is a config setting that defaults to `units.bendingRatio()`. The per-hinge constant must then be `kb / ℓ_hinge`. (Note: `units.bendingRatio()` currently returns `d² / (30 · L_c²)`, about 5.3 × 10⁻⁷, not the `d² / (16 · L_c²)` written above; the `/16` version is commented out in `units.py`.)
- Results convert back with `c_s = c~_s · L_c / T_c` and `λ = λ~ · L_c`. The dimensionless wavelength is `λ~ = c~_s · T = 10 · c~_s`.
