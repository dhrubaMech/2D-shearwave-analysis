# sws2D Code Review: Issues Affecting Result Accuracy

Review of the 2D fiber-network shear wave simulation (`main.py`, `constitutiveModel.py`, `dropFibers.py`, `fiberDiscretize.py`, `geomProps.py`, `splitSample.py`).

The biggest issue is that the results folder is a mesh-convergence study, but four separate things in the code change with the discretization `dr`. If you compare results across `dr`, you'll see differences that come from the model itself, not from discretization error.

Recommended order: fix items 2–5 before trusting any mesh-convergence comparison, and items 6–8 before trusting the absolute wave speeds.

**How to read this file:** each item has an **Issue** section describing the problem in the original code. Items marked `[x]` also have a **Fix** section describing what was changed, with the original and new code. See also `NON_DIMENSIONALIZATION.md`.

## Status summary

| # | Item | Status |
|---|---|---|
| 1 | Syntax error in `Dr` list | Fixed |
| 2 | Node mass doesn't scale with `dr` | Fixed |
| 3 | Bending stiffness doesn't scale with `dr` | Fixed |
| 4 | Crosslinks depend on `dr` | Fixed |
| 5 | Fiber dropping depends on `dr` | Fixed |
| 6 | Clamped side walls close to the push | Fixed (assumes small wavelength) |
| 7 | End reflections | Fixed (with item 6) |
| 8 | "Random" network not isotropic | Fixed (orientation bias; `l0 = 100` kept) |
| 9 | Crosslinks placed by proximity | Fixed (with item 4) |
| 10 | Fiber end nodes have twice the mass | Fixed |
| 11 | Push force definition | Fixed |
| 12 | Saved frames not evenly spaced | Fixed |
| 13–15 | Smaller issues | Open (15: seed added) |
| 16 | Latent bugs | Fixed |
| 17 | Drag doesn't scale with `Ks` | Open |
| 18 | Bending stiffness too small | Withdrawn (PDF constants) |
| 19 | Geometry mismatch | Resolved (study constants) |
| 20–21 | PDF arithmetic and setup | Open (PDF only) |
| 22 | Wavelength vs domain | Open (assumed small for now) |

---

## Blocker

### [x] 1. `main.py` has a syntax error and won't run

**Issue:** a comma was missing in the `Dr` list (`main.py`, line 36), so Python couldn't parse the file.

**Fix:** added the missing comma.

```python
# Before
Dr = [0.0075, 0.005 0.0025, 0.001, 0.0005]
# After
Dr = [0.0075, 0.005, 0.0025, 0.001, 0.0005]
```

---

## Things that change with `dr` and break mesh convergence

### [x] 2. Node mass doesn't scale with `dr`

**Issue:** in `constitutiveModel.py`, `fibFrac` is the inverse of node mass, and it was set as `fibFrac = dr/nodeLengths`. That is about 1 for every node, so each node had unit mass whatever the spacing, and mass per unit length was about `1/dr`. Fiber stiffness `ks` is a force per unit strain (axial stiffness `EA`), so the wave speed along a fiber went like `sqrt(ks*dr)`. Halving `dr` dropped wave speeds by about 30%.

Under the non-dimensionalization, the reference mass `ρΔV` is the mass of one `L_c` of fiber, so the dimensionless mass per unit length should be exactly 1. The old code gave about 133× that at `dr = 0.0075`.

**Fix:** node mass is now `rho * nodeLengths`, with `rho = 1`. The push force had to change too, otherwise its acceleration would grow as `1/dr`: `f0` is now a load per unit fiber length, applied at each node as `f0 * nodeLengths`.

`main.py`:
```python
# Before
f0      = ks*(W*0.5)*0.05

# After
drRef = 0.0075                         # defined once, next to Dr: reference resolution, fixed when varying dr
rho   = 1.0                            # fiber linear mass density; reference mass = rho*A*Lc, so 1 in non-dim units
f0    = ks*(W*0.5)*0.05/drRef          # ARF amplitude, force per unit fiber length
simParams = (ks,kb,epm,drag,Nt,dt,T,saveFreq,f0,fcycle,kc,rho)   # rho appended as 12th entry
```

`constitutiveModel.py`:
```python
# Before
fibFrac[fi,:len(fib)]   = dr/nodeLengths[fib]
fx += patchMask*ARF*np.sin(2*np.pi*ni*dt/T)*ARFmask[ni]

# After
rho = simParams[11]
fibFrac[fi,:len(fib)]   = 1.0/(rho*nodeLengths[fib])   # inverse node mass
nodeLen[fi,:len(fib)]   = nodeLengths[fib]             # new array, passed to parallelizeSolver
fx += patchMask*ARF*nodeLen[fi,:]*np.sin(2*np.pi*ni*dt/T)*ARFmask[ni]
```

**Effect:**
- The total push force equals the earlier runs at `dr = 0.0075`.
- Waves are about `1/sqrt(dr)` ≈ 11× faster than before, so earlier results are not a valid baseline (see item 22).
- Any script that unpacks the whole `SimParams` pickle needs one more variable for `rho`.

### [x] 3. Bending stiffness doesn't scale with `dr`

**Issue:** the bending term itself is correct: it's the exact gradient of the energy `kb*(1-cos θ)` at each node. But a discrete hinge like that matches a continuous beam only if the hinge constant equals `EI/ds`. With the hinge constant held at `kb = 1e-6*ks`, the effective bending rigidity was `kb*dr`, so fibers got softer in bending as `dr` was refined (15× softer at `dr = 0.0005` than at `0.0075`). It also varied between fibers, because node spacing isn't uniform (item 13).

**Fix:** `kb` now means the bending rigidity `EI`, a fixed fiber property. Each hinge gets its own constant, `kb / (hinge rest length)`, where the hinge rest length is the average of the two neighboring segments.

`main.py`:
```python
# Before
kb   = (1e-6)*ks                       # bending stiffness
# After
kb   = (1e-6)*ks                       # bending rigidity EI = Ks*I/(A*Lc^2) (per-hinge constant is kb/hinge length)
```

With the study's characteristic values (`L_c = 100 µm`, `d = 0.4 µm`), `I/(A·L_c²) = d²/(16·L_c²) = 1e-6`, so `1e-6*ks` is the physical bending rigidity `EI` (see `NON_DIMENSIONALIZATION.md`, section 8). The value stays as it was; only its meaning changed, from hinge constant to `EI`. An intermediate version, `kb = 1e-6*ks*drRef`, preserved the old hinge stiffness at `dr = 0.0075`, but it made `EI` 133× too small and has been reverted.

`constitutiveModel.py`:
```python
# Added before the time loop
kbHinge = kb/(0.5*dl0[:,:-1] + 0.5*dl0[:,1:])   # padded hinges have infinite length -> 0

# In parallelizeSolver: the argument kb was replaced by kbHinge, and each hinge's
# three force terms are multiplied by its own constant
kbh  = kbHinge[fi,:]
fxb[1:-1] += kbh*( ...same expression as before... )
fxb[ :-2] += kbh*( ... )
fxb[2:  ] += kbh*( ... )          # same for fyb
fx = fxs + fxb                    # was: fx = fxs + kb*fxb
fy = fys + fyb
```

**Effect:**
- Bending rigidity is now the same at every `dr`.
- Hinges are `1/ℓ_hinge` stiffer than in the original code, i.e. 133× at `dr = 0.0075`, because the original code was missing the division by hinge length.
- Timestep: the bending limit shrinks as `dr²`. `dt = 1e-4` is fine at `dr = 0.0075` and `0.005`. `dr = 0.001` and `0.0005` need about `dt ≈ 1e-5`.

### [x] 4. Crosslinks depend on `dr`, and can join a fiber to itself at fine `dr`

**Issue:** `fusecrit` is fixed at 0.0075, so any two nodes between 0.00075 and 0.00375 apart get linked.
- For `dr` of 0.0025, 0.001 and 0.0005, the node spacing along a single fiber is below 0.00375. Neighboring nodes on the *same* fiber then become candidate crosslinks, which artificially stiffens the fibers.
- In general, finer `dr` puts more node pairs near each fiber crossing, so how many crosslinks you get, and where, changes with resolution.

**Fix:** crosslinks are no longer found by node proximity. They are placed at the true geometric crossings of fibers, which also fixes item 9.

1. **Crossings are found before discretizing.** The new `geomProps.findFiberCrossings` computes every crossing between the straight 2-node fibers left by `networkCleaner`, using vectorized segment intersection. Two straight fibers cross at most once, and a fiber can't cross itself.
2. **Linked crossings are chosen independently of `dr`.** Each crossing gets one random draw `u`, and it is linked if `u < crossLinkDens`. The crossings and draws come from the undiscretized fibers, so the same crossings are chosen at every `dr`.
3. **A node is placed exactly at each linked crossing.** While discretizing each fiber, the nearest node is moved onto the crossing, and both fibers' nodes get identical coordinates. Edge cases:
   - If that node is already taken, the crossing is inserted as an extra node.
   - A crossing within `h/4` of the previous crossing node on the same fiber shares that node, to avoid very short segments. That link then has a small rest length.
   - Crossings within half a spacing of a fiber end (a clamped boundary node), or on a dropped fiber, are not linked.
4. **Links are zero-rest-length linear springs:** `F = −kc·(r1 − r2)`. The old strain-based force divided by the rest length, which is now zero.

`fiberDiscretize.py`: rewritten. Its signature changed from `fiberDiscretize(x0,y0,fibers,dr)` to `fiberDiscretize(x0,y0,fibers,dr,crossLinkDens)`, and it now also returns `crossLinkedPairs, crossLinksLengths`. It prints the number of crossings and the number linked.

`dropFibers.generateNetwork`:
```python
# Before
def generateNetwork(Domain,L,W,l0,th0,thw,Lfib,dr,fusecrit,crossLinkDens,scale):
    (x0,y0,fibers) = fiberDiscretize(x0,y0,fibers,dr);
    (crossLinkedPairs,crossLinksLengths) = generateCrossLinksNew(x0,y0,fibers,fusecrit,crossLinkDens)
# After
def generateNetwork(Domain,L,W,l0,th0,thw,Lfib,dr,crossLinkDens,scale):
    (x0,y0,fibers,crossLinkedPairs,crossLinksLengths) = fiberDiscretize(x0,y0,fibers,dr,crossLinkDens)
```

`constitutiveModel.parallelizeCrossLinkForceCalc`:
```python
# Before
eps = dl/cdl0 - 1.0
fs  = kc*eps
fxc[fi1,p1] += -fs*dx/dl          # same for y and the other node
# After
if cdl0 > 0.0:
    dl  = np.sqrt(dx*dx + dy*dy)
    fac = kc*(1.0 - cdl0/dl)
else:
    fac = kc
fxc[fi1,p1] += -fac*dx            # same for y and the other node
```

`main.py`:
```python
# Before
fusecrit = 0.0075
(x0, y0, ...) = generateNetwork(Domain, L, W, l0, th0, thw, Lfib, dr, fusecrit, crossLinkDens, scale)
kc   = 1.0*ks                            # stiffness of the bonds
# After
np.random.seed(samp)                   # same network and crosslinks for every dr
(x0, y0, ...) = generateNetwork(Domain, L, W, l0, th0, thw, Lfib, dr, crossLinkDens, scale)
kc   = 1.0*ks/drRef                    # crosslink spring stiffness, force per length (links have zero rest length)
```

**Effect:**
- `crossLinkDens` now means the fraction of fiber crossings that are linked, not the fraction of nearby node pairs. Results at `crossLinkDens = 0.2` are not comparable with earlier runs.
- `kc` now has units of force per length. It should act as a weld: check that doubling `kc` doesn't change the measured wave speed.
- `fusecrit` and `generateCrossLinksNew` are no longer used. `crossLinksLengths` is mostly zeros, and the pickle format is unchanged.
- The joint still lets the fibers rotate relative to each other, as before.
- Stability: at `dr = 0.0005`, `kc = ks/drRef` gives about `dt·ω ≈ 0.07`, well within the stable range. The shortest possible segment is now `h/4`.

### [x] 5. Fiber dropping depends on `dr`

**Issue:** `fiberDiscretize` discards any fiber with fewer than 5 nodes, meaning fibers shorter than about `4*dr`. Each resolution therefore simulates a slightly different network.

**Fix:** fibers are now dropped by a fixed physical length, `lmin = 4*drRef = 0.03`, instead of by node count. At `dr = 0.0075` this drops the same fibers as before, and every other `dr` now keeps the same set.

Dropping is still needed. Corner pieces left by the sample cut can be tiny, and discretizing them would create segments far shorter than `dr`, forcing a much smaller timestep. Fibers with fewer than 3 nodes also break `calcFibSegmentLength`.

`fiberDiscretize.py`:
```python
# Before
def fiberDiscretize(x0,y0,fibers,dr,crossLinkDens):
    keep   = Nsegs + 1 >= 5                     # If a fiber has less than 5 nodes drop it.
# After
def fiberDiscretize(x0,y0,fibers,dr,crossLinkDens,lmin):
    if dr > lmin/4:
        raise ValueError(...)                   # the shortest kept fiber needs at least 5 nodes
    keep   = fiblen >= lmin
```

`main.py`:
```python
# Added next to drRef
lmin  = 4*drRef                            # fibers shorter than lmin are dropped; fixed length so the network is the same for every dr
# generateNetwork(...) now takes lmin as its last argument
```

`dropFibers.generateNetwork` takes `lmin` as a new last argument and passes it on to `fiberDiscretize`.

**Effect:**
- With the seed from item 4, a given sample now has exactly the same fibers at every `dr`.
- `dr` coarser than `lmin/4 = 0.0075` stops with an error.
- What still depends slightly on `dr`: a crossing within half a node spacing of a fiber end isn't linked, so at coarse `dr` a few crossings near the boundaries drop out. This effect shrinks as `dr` is refined.

---

## Setup and physics problems

### [x] 6. The clamped side walls are very close to the push

**Issue:** the sample is 0.5 wide, the push is in `x`, and all four edges are clamped. The walls are only 0.25 from the push center. The sample acts as a narrow channel, so you'll measure a dispersive guided wave rather than a bulk shear wave, and side-wall reflections arrive almost immediately.

**Fix:** absorbing sponge layers on all four edges, a wider sample, and a push size that no longer depends on `W`.

**Assumption:** the shear wavelength is small enough for the current `L = 2`. It's set through `csRatio = c_s/c_bar = 0.005` (about 10 m/s), which gives a wavelength `λ~ = T·csRatio·sqrt(Ks)` of 0.05 at 2 MHz up to 0.2 at 0.5 MHz. Replace `csRatio` with the measured value once step 0 has been run (one short run to measure `c_s`).

`main.py`:
```python
# Before
W      = 0.5*scale                     # sample width
f0     = ks*(W*0.5)*0.05/drRef
simParams = (ks,kb,epm,drag,Nt,dt,T,saveFreq,f0,fcycle,kc,rho)

# After
W      = 1.0*scale                     # sample width; must fit 2*(sponge + clean region) at the longest wavelength
f0     = ks*(0.5*0.5)*0.05/drRef       # magnitude of the earlier W = 0.5 setup, no longer tied to W
patchRadius   = 0.5/6                  # ARF patch radius, independent of W (radius of the earlier W = 0.5 setup)
csRatio       = 0.005                  # ASSUMED shear wave speed / bar wave speed (~10 m/s); replace with the measured value
lam           = T*csRatio*np.sqrt(ks)  # dimensionless shear wavelength
spongeWidth   = lam                    # sponge thickness ~ one wavelength
spongeDragMax = 14.0/T                 # ~99% amplitude loss over a round trip through the sponge
simParams = (ks,kb,epm,drag,Nt,dt,T,saveFreq,f0,fcycle,kc,rho,spongeWidth,spongeDragMax,patchRadius)
```

`constitutiveModel.py`:
```python
# Added before the time loop: per-node drag from the initial positions
edgeDist    = np.minimum(np.minimum(xn, W - xn), np.minimum(yn, L - yn))
spongeDepth = np.clip(1.0 - edgeDist/spongeWidth, 0.0, 1.0)     # 0 in the interior, 1 at the edge
dragNode    = drag + spongeDragMax*spongeDepth**2

# parallelizeSolver: scalar drag replaced by dragNode, new argument patchRadius
patchDia  = 2*patchRadius                                         # was: W/3
vx[fi,:] += dt*(-dragNode[fi,:]*vx[fi,:] + fibFrac[fi,:]*fx)      # was: -drag*vx[fi,:]
```

**Effect:**
- Waves leaving the clean interior are damped before they reach the clamped edges, and damped again on the way back. The edges stay clamped to hold the network.
- The drag rises gradually (quadratic profile) to avoid reflections from the sponge itself.
- `spongeDragMax = 14/T` comes from requiring about 99% amplitude loss over a round trip through a layer one wavelength thick. It's the same at every frequency; only the thickness changes with `Ks`.
- At 0.5 MHz, the clean half-width is `0.5 − 0.2 = 0.3` (1.5 wavelengths), and the clean half-length is `1 − 0.2 = 0.8` (4 wavelengths).
- `W = 1.0` doubles the node count. The network is new, so earlier results aren't comparable.
- Measure only in the clean interior, outside the sponge layers and away from the push patch.
- Still to check: rerun one case with `W` doubled and with `spongeWidth` doubled. The measured `c_s` shouldn't change.
- Unchanged here: the background `drag` (item 17) and the force waveform and Gaussian width (item 11).

### [x] 7. End reflections are likely

**Issue:** the push runs for 5 cycles (50 time units), and the clamped top and bottom are only 1 unit from the push. Check that `c * 5T` is less than about 1 for your wave speed `c`. If not, reflected waves overlap the forcing and you get standing waves, which bias time-of-flight or phase-velocity estimates.

**Fix:** fixed together with item 6. The sponge layers also run along the top and bottom edges, so waves reaching the ends are absorbed instead of reflected.

### [x] 8. The "random" network isn't actually isotropic

**Fix:** a new generator, `dropFibersIsotropic` in `dropFibers.py`. The original `dropFibers` and `getFiber` are kept unchanged and can be selected with `fiberGen="square"`.
- Fiber centres are uniform in a disk around the sample centre `(Domain/2, Domain/2)`, with radius `R = half-diagonal of sample + l0/2`.
- Angles come from `getPDF(th0,thw)`, as before.
- Fibers are full segments of length `l0` and are not clipped. A disk has no preferred direction, so the chord-length bias is gone. This works for the aligned case too.
- Fiber density is kept: `N = (Lfib/Domain²)·πR²/l0`.
- Fibers that can't reach the sample (farther than the half-diagonal from its centre) are discarded before `cutSample`.
- The output format is the same as `dropFibers`, so `cutSample`, `networkCleaner` and `fiberDiscretize` are unchanged.

`dropFibers.generateNetwork`:
```python
# Before
def generateNetwork(Domain,L,W,l0,th0,thw,Lfib,dr,crossLinkDens,scale,lmin):
    (x0,y0,fibers,l,fc) = dropFibers(Domain,Domain,l0,th0,thw,0.0,Lfib)
# After
def generateNetwork(Domain,L,W,l0,th0,thw,Lfib,dr,crossLinkDens,scale,lmin,fiberGen="isotropic"):
    if fiberGen == "isotropic":
        (x0,y0,fibers,l,fc) = dropFibersIsotropic(Domain,L,W,l0,th0,thw,Lfib)
    else:
        (x0,y0,fibers,l,fc) = dropFibers(Domain,Domain,l0,th0,thw,0.0,Lfib)
```

`main.py`: `generateNetwork(..., lmin, fiberGen="isotropic")`.

**Effect:**
- `l0 = 100` (10 mm) is kept by choice, so fibers still span the 200 × 100 µm sample with no free ends inside it. That's consistent with fibrils much longer than the sample.
- The random-number sequence differs from the old generator, so networks for a given seed are new.
- Still to check: a histogram of fiber angles, weighted by length inside the sample, should be flat for "random".

**Issue:** with `l0 = 100` in a 20×20 deposition domain, every fiber is clipped to the domain, which causes two problems:
- **Orientation bias:** a line's chance of being generated is proportional to its length inside the domain. Lines through the center at 45° are about 1.41× longer than horizontal or vertical ones (28.3 versus 20), so diagonal fibers are over-represented in the central sample.
- **No free fiber ends:** every fiber spans the whole sample, so `l0` has no effect.

Possible fix: sample lines uniformly by angle and offset, or use `l0` much smaller than `Domain`.

### [x] 9. Crosslinks are placed by proximity, not at real intersections

**Fix:** fixed together with item 4. Crosslinks are now placed at true fiber crossings with zero-rest-length springs, so link count, placement and stiffness no longer depend on node positions or fiber orientation.

**Issue:**
- `crossLinkDens = 0.2` is the fraction of nearby node *pairs*, not of fiber crossings. One crossing can get several links while another gets none.
- Nearly parallel fibers produce many pairs and perpendicular crossings few, so how connected the network is depends on orientation.
- Each link's stiffness is `kc/cdl0`, and `cdl0` ranges from 0.00075 to 0.00375, so links vary by about 5× in stiffness at random.

Possible fix: `doTheyIntersect` already exists. Inserting a shared node at each real crossing would be more accurate.

### [x] 10. Fiber end nodes get twice the correct mass

**Fix:** in `geomProps.calcFibSegmentLength`, each end node now carries half of its single neighboring segment, so a fiber's node lengths add up exactly to its length.

```python
# Before
dseg[0] = 1.0*dseg[1]
dseg[-1] = 1.0*dseg[-2]
# After
dseg[0] = 0.5*dl[0]
dseg[-1] = 0.5*dl[-1]
```

**Effect:** this corrects the node mass (`rho*nodeLengths`) and the push force (`f0*nodeLen`) at fiber ends. With `l0 = 100`, every fiber end is a clamped boundary node, so current results barely change. It matters when fibers can end inside the sample. To check it, confirm that `sum(nodeLengths[fib])` equals each fiber's length.

**Issue:** in `geomProps.calcFibSegmentLength` (lines 11–12), `dseg[0] = dseg[1]` gives the first and last nodes a full segment's length instead of half. Since item 2, node mass is `rho * nodeLengths`, so this is wrong mass on every node clamped to a boundary.

```python
dseg[0] = 1.0*dseg[1]
dseg[-1] = 1.0*dseg[-2]
```

### [x] 11. The push force definition is off in two ways

**Fix:**
- **Smooth spatial profile:** a Gaussian with its peak `f0` at the push centre and width `σ = patchRadius/2`. It's 13.5% of the peak at `patchRadius` and cut off at `3σ`, where it's about 1.1% of the peak. The hard patch edge is gone.
- **Computed once:** the profile is built from the initial positions and weighted by `nodeLen`, so nodes no longer switch the force on and off as they move. It's also cheaper, because distances are no longer computed every step.
- **Selectable waveform:**
  - `"sin"`: `sin(2πt/T)`, the earlier behaviour, a zero-mean push and pull at `f`.
  - `"arf"`: `(1 − cos(4πt/T))/2`, non-negative like an intensity-driven radiation force. Its oscillating part is at `2f`.

`main.py`:
```python
arfSigma    = patchRadius/2            # Gaussian width of the ARF; force is f0 at the centre, 13.5% at patchRadius, cut off at 3*sigma
arfWaveform = "sin"                    # "sin": zero-mean push/pull at f | "arf": (1-cos(2wt))/2, non-negative, oscillates at 2f
simParams = (..., spongeWidth,spongeDragMax,patchRadius,arfSigma,arfWaveform)   # entries 15 and 16 added
```

`constitutiveModel.py`:
```python
# Before (inside parallelizeSolver, every step)
dist      = np.sqrt((xn[fi,:] - cx)**2 + (yn[fi,:] - cy)**2)
patchMask = np.where(dist < patchDia/2,True,False)
ARF       = f0*np.exp(-0.5*(dist/(stdev))**2)                 # stdev = 0.2 > patch radius
fx       += patchMask*ARF*nodeLen[fi,:]*np.sin(2*np.pi*ni*dt/T)*ARFmask[ni]

# After: profile once, before the time loop
r0 = np.sqrt((xn - W/2)**2 + (yn - L/2)**2)
arfProfile = f0*np.exp(-0.5*(r0/arfSigma)**2)*(r0 < 3*arfSigma)*nodeLen
# waveform once per step, in the time loop
arfNow = np.sin(2*np.pi*ni*dt/T)*ARFmask[ni]                    # "sin"
arfNow = 0.5*(1.0 - np.cos(4*np.pi*ni*dt/T))*ARFmask[ni]        # "arf"
# inside parallelizeSolver (arguments f0, ARFmask, nodeLen, patchRadius replaced by arfProfile, arfNow)
fx += arfProfile[fi,:]*arfNow
```

**Effect:**
- The peak stays at `f0`, but the total force is about half of before (≈ `2σ²/(0.93·patchRadius²)` ≈ 0.54), because the old profile was nearly flat out to the patch edge.
- With `"arf"`, the force has a non-zero mean, so it also produces a steady push plus a transient. Its oscillating part is at `2f`, so a given `Ks` corresponds to twice the frequency.
- The total force amplitude is printed at the start of each run. It should stay the same across `dr`.
- `maskingPatchAndARFv2` is unused and still uses the old push definition (its `dist` bug is fixed in item 16).

**Issue:**
- The Gaussian width (`stdev = 0.2`) is larger than the patch radius (`W/6 ≈ 0.083`). The force is therefore nearly uniform across the patch with a sharp cutoff at its edge, which adds high-frequency content.
- The patch mask is recalculated from the *deformed* positions every step, so nodes moving across the edge switch the force on and off. Compute the mask from the initial positions instead.

### [x] 12. Saved frames aren't evenly spaced

**Fix:** frames are saved every exactly `T/dt/framesPerPeriod` steps, starting from the initial state. **Frame `k` is the state at time `t = k·saveFreq·dt`.**

`main.py`:
```python
# Before (top of file, and inside the Ks loop)
saveFreq4 = int((T/dt)*0.02)+1                 # = 2001
NsaveInterval = [saveFreq4]
saveFreq= NsaveInterval[kk]                    # IndexError with more than one Ks (item 16)
Nt      = int(2*fcycle*T/dt)

# After
framesPerPeriod = 50                       # saved frames per ARF period; T/dt must be divisible by it
stepsPerPeriod = int(round(T/dt))
if stepsPerPeriod % framesPerPeriod != 0:
    raise ValueError(...)
saveFreq= stepsPerPeriod//framesPerPeriod   # = 2000; frame k is at time k*saveFreq*dt
Nt      = int(round(2*fcycle*T/dt))         # round avoids losing a step to floating point
```

`constitutiveModel.py`:
```python
# Before: saved after the step when ni == 0 or (ni+1) % saveFreq == 0
#         -> t = dt, 2001*dt, 4002*dt, ... (first gap 2000 steps, then 2001)
# After: the save block moved into saveFrame(); called before the step, plus once at the end
for ni in range(Nt):
    if ni%saveFreq == 0:
        saveFrame(ni,Nsave)                 # state at t = ni*dt = Nsave*saveFreq*dt
        Nsave += 1
    ...
if Nt%saveFreq == 0:
    saveFrame(Nt,Nsave)                     # final state at t = Nt*dt
```

**Effect:**
- With `T = 10` and `dt = 1e-4`, frames are 2000 steps apart: exactly 50 per period, aligned with the forcing.
- There are 501 frames (`t = 0` to `Nt·dt`), which fit the existing arrays.
- Frame 0 is now the undeformed initial state; before, it was the state after one step.
- In post-processing, use `t_k = k * saveFreq * dt` (and `× T_c` for physical time).
- Raise `framesPerPeriod` (for example to 100 or 200) for finer arrival-time resolution, at the cost of more storage.

**Issue:** `saveFreq = int((T/dt)*0.02)+1` comes out to 2001 steps instead of 2000, so frames drift relative to the forcing period. Frames are also saved when `ni == 0` and then whenever `(ni+1) % saveFreq == 0`, so the first gap is 2000 steps and the rest are 2001. If post-processing assumes a frame time of `k*saveFreq*dt`, phase and arrival times will be slightly off. Also, 50 frames per period limits how precisely you can time the wave.

---

## Smaller issues

### [ ] 13. Node spacing

**Issue:** `Nsegs = int(fiblen/dr)+1` gives spacing between `dr` and `2dr` on short fibers. Rounding up instead keeps spacing at or below `dr`. (Bending stiffness now accounts for each hinge's actual length, per item 3, but the resolution is still uneven.)

### [ ] 14. Damping

**Issue:** `drag = 0.05` against a forcing frequency of about 0.63 makes the measured speed depend slightly on frequency.

### [ ] 15. Reproducibility

**Issue:** there's no random seed, so you can't regenerate the same network for comparisons.

**Partial fix (with item 4):** `main.py` now calls `np.random.seed(samp)` before `generateNetwork`, so sample `samp` gives the same fibers and crosslinks for every `dr`. Still open: seeds are per sample number only, so changing other parameters that consume random numbers changes the network.

### [x] 16. Latent bugs

**Issue:** these don't affect the current settings:
- `cutSample` uses `Lsup` instead of `Wsup` for the second width cut, which matters only for a non-square domain.
- `NsaveInterval[kk]` will raise an IndexError if the other `Ks` values are turned back on.
- `nodes_wrt_bins` uses `row*divL` where it should use `row*divW`, and counts points on bin edges twice. This matters if it's used for post-processing.
- `maskingPatchAndARFv2` refers to `dist`, but the array is named `dis`.

**Fix:**
- `splitSample.cutSample`: the second width cut now uses `Wsup/2 + Lx/2` instead of `Lsup/2 + Lx/2`.
- `NsaveInterval[kk]`: fixed with item 12. `saveFreq` is now computed for each `Ks`.
- `geomProps.nodes_wrt_bins`:
  - The bin index is now `col + row*divW`.
  - Bins are half-open `[lo, hi)`, with the last row and column also including their upper edge, so each point is counted once.
  - Points outside every bin get `BinIndex = -1` instead of silently landing in bin 0.
- `constitutiveModel.maskingPatchAndARFv2`: the array is renamed `dis` → `dist`. The function is still unused, and it has the old push definition from before item 11.
- Also found: `cutSample` imported `plotFibers`, which isn't in the project folder and was only used in commented-out lines. Unless it was installed elsewhere, every run would have failed with an ImportError. The import is removed. The test blocks (`if __name__ == "__main__":`) in `splitSample.py` and `dropFibers.py` still import `plotFibers` and `percolation`, but those blocks only run when the file is run directly.

---

## Findings from the non-dimensionalization document

Source: `Transmitting_frequency_and_time_period__derivation_ June11th_2024.pdf`

### [ ] 17. Drag doesn't scale with `Ks`

**Issue:** in the document, `E`, `A` and `ρ` are fixed and `Tc = sqrt(Ks/2.77e19)`, so `Ks` only sets the time unit. `kb`, `kc` and `f0` are all proportional to `ks`, which is consistent. But a drag coefficient divided by mass, made dimensionless, scales like `T`, i.e. `sqrt(Ks)`. Keeping `drag = 0.05` for every `Ks` means each `Ks` case has a different physical damping. It should be `drag = drag_phys * Tc`, i.e. `drag ∝ sqrt(Ks)`.

### [x] 18. Bending stiffness is far too small (withdrawn)

**Resolution:** this finding was based on the PDF's constants (`L_c = 300 nm`). With the study's values (`L_c = 100 µm`, `d = 0.4 µm`), `I/(A·L_c²) = 1e-6`, so `kb = 1e-6*ks` is the correct bending rigidity (see item 3 and `NON_DIMENSIONALIZATION.md`, section 8). The original text is kept below for reference.

**Original issue:** equation (4) of the document gives the dimensionless bending rigidity as `Ks * I/(A*L^2)`. For a round fiber, `I/A = r^2/4`, so this is `r^2/(4*L^2) = 0.111` for `r = 0.2 µm` and `L = 0.3 µm`. You'd expect `kb ≈ 0.111*Ks`.

After the item 3 fix, `kb` in `main.py` is the bending rigidity, and the per-hinge constant is computed in the code. The current value, `1e-6*ks*0.0075`, is about 13 million times smaller than `0.111*ks`. When raising `kb`, check `dt` at the finest `dr`: a roughly estimated stability limit at `kb ≈ 0.111*Ks` is near `dt = 1e-4` already at `dr = 0.0075`.

### [x] 19. The geometry doesn't fit together (resolved)

**Resolution:** with `L_c = 100 µm`, the sample is 200 × 100 µm and segments at `dr = 0.0075` are 0.75 µm, which is consistent with 0.4 µm fibrils. The finest `dr` values (100 nm and 50 nm) are below the fibril diameter. That's fine numerically, but it's finer than the physics needs. The original text is kept below for reference.

**Original issue:** `A = 0.1256 µm^2` means a fiber radius of 0.2 µm, so the fibers are 0.4 µm thick. The sample is `0.5*L_c = 0.15 µm` wide, narrower than a single fiber, and segments at `dr = 0.0075` are only 2.25 nm long. Even the ×10 domain in the document (6 × 1.5 µm) only fits a few fiber diameters across. Either `A` or `L_c` doesn't match the intended physical system, and both feed directly into `Tc` and `kb`.

### [ ] 20. The shear-wave-speed numbers on the last page don't follow from the formula

**Issue:** with `slope = 0.25` and `vs = slope*Lc/Tc`:
- Case I: `0.25 × 0.3 / 0.0134 ≈ 5.6 m/s`, but the document says 23.5.
- Case II: about 4.7 m/s, but the document says 27.2.
- Case III: about 4.4 m/s, but the document says 33.4.
- `Ks = 1`: about 395 m/s, but the document says 5.

The document's values also increase with `Tc`, while the formula makes speed decrease with `Tc`. Unless each case had a different slope, those numbers need rechecking.

Sanity check after the item 2 fix: the dimensionless bar wave speed (the speed of a stretching wave along one fiber) is `sqrt(Ks)`. In physical units that's `sqrt(E/ρ) ≈ 1581 m/s` for every `Ks`, so the network's shear wave speed should come out well below that.

### [ ] 21. `main.py` doesn't match the document's final setup

**Issue:** the code has `Ks` of about 1–15, `scale = 1`, `L = 2`, `dt = 1e-4` and `Lfib = 60000`. The document ends with `Ks` of 5000–8000, the ×10 domain, `dt = 0.001` and `Lfib = 40000`. The "Freq = 100Hz" comment in `main.py` is wrong under either setup: `Ks = 0.96` gives about 0.5 GHz.

### [ ] 22. Expect the wavelength to outgrow the domain after the mass fix

**Status:** for now, the wavelength is assumed small enough for `L = 2` (`csRatio = 0.005` in item 6). This stays open until step 0 measures `c_s`. With `T = 10` fixed by the frequency, the domain has to be sized to `λ = c_s/f`, not the other way round.

**Original issue:** with `ρ = 1` (item 2), waves are about `1/sqrt(dr)` ≈ 11× faster than in the earlier runs. At `τ = 10`, the wavelength will likely exceed the 2-unit sample length. Shorten `T` or enlarge the domain, and check `wavelength << L/2`.
