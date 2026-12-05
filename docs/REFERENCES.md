# References

Papers collected while checking the shear-wave speeds from sws2D against real tissue.

How this list was built:
- Numbers are quoted from each paper's abstract or the excerpt returned by the search, not from a full reading.
- Where an author list wasn't certain, the paper is listed by title.
- Lines marked "(estimate)" are calculations made in our discussion, not values from the paper.

---

## 1. Tissue shear waves at MHz frequencies

| Paper | Frequency | Shear speed | Note |
|---|---|---|---|
| [Frizzell, Carstensen & Dyro 1976, JASA 60:1409](https://doi.org/10.1121/1.381236) | 2-14 MHz | 9-100 m/s | amplitude falls e-fold within 0.3-5 um |
| [Madsen, Sathoff & Zagzebski 1983, JASA 74:1346](https://doi.org/10.1121/1.390158) ([PDF](https://www.brl.uiuc.edu/brp/pdfs/Madsen-JASA-1346-1983.pdf)) | 2-14 MHz | around 50 m/s; calfskin 61-67 m/s at 4.8 MHz | speed and attenuation rise with frequency |
| [Carstensen & Parker 2014, "Physical Models of Tissue in Shear Fields", UMB](https://www.sciencedirect.com/science/article/pii/S0301562913011447) | review | - | viscosity dominates above about 100-200 Hz |

**Frizzell, Carstensen & Dyro (1976)**
- Canine liver, kidney, muscle and packed red blood cells, 2-14 MHz, 25 C.
- Shear speed c_s = 900-10,000 cm/s, i.e. **9-100 m/s**.
- Attenuation 2,000-30,000 Np/cm, so the amplitude drops by 1/e within **0.3-5 um**.
- Shear stiffness below 10^7 dyn/cm^2 (below 1 MPa); shear viscosity 4-30 cP.
- These viscosities are orders of magnitude lower than values measured at 0.5-5 kHz.
- Relevance: the only direct tissue data near the push frequencies in sws2D, together with Madsen 1983. Extrapolating these viscosities to 0.75-2 MHz with a Voigt model gives about 6-27 m/s (estimate).

**Madsen, Sathoff & Zagzebski (1983)**
- Bovine calfskin, liver, cardiac muscle and striated muscle, plus tissue-mimicking gels, about ten frequencies between 2.5 and 14 MHz.
- Shear attenuation is about **10^4 times** the longitudinal attenuation.
- Shear speeds are "only a few percent" of the longitudinal speed, **around 50 m/s**; calfskin 60.9 m/s (repeat 67.3 m/s) at 4.8 MHz.
- Both speed and attenuation increase with frequency; scatter is large, with standard deviations sometimes as large as the values.
- Voigt-model fit for liver: shear modulus 0.0023 x 10^7 dyn/cm^2 (about 2.3 kPa).
- Relevance: confirms that tissue shear waves at MHz are tens of m/s and very strongly damped.

**Carstensen & Parker (2014)**
- Soft-tissue shear moduli start at about 1 kPa; viscosities from about 1 Pa s; density about 1000 kg/m^3.
- The change from stiffness-dominated to viscosity-dominated waves happens at about 1000 rad/s (**100-200 Hz**). At that frequency, amplitude drops by about 10x per wavelength.
- At high frequency, the speed follows the viscosity (Voigt model: c grows like sqrt(omega)) and absorption is severe.
- Tissue viscosities at audible frequencies are orders of magnitude higher than at MHz (citing Frizzell 1976).
- Normal liver: 1.0-1.5 m/s.
- Relevance: the sws2D model has no viscous stress on the rate of shear, which is what controls tissue shear waves at MHz.

---

## 2. Clinical ARF shear-wave elastography: what frequency the shear wave has

| Paper | Push (ultrasound) | Shear-wave frequency | Shear speed |
|---|---|---|---|
| [Sarvazyan, Urban & Greenleaf 2013, "Acoustic Waves in Medical Imaging and Diagnostics", UMB](https://pmc.ncbi.nlm.nih.gov/articles/PMC3682421/) | tone bursts of 50-1000 us | 50-1000 Hz | 0.5-12 m/s |
| ["Production of acoustic radiation force using ultrasound: methods and applications"](https://pmc.ncbi.nlm.nih.gov/articles/PMC6375512/) | single push of 100-800 us | broadband, set by focus size, push length and stiffness | - |
| ["Shear Wave Elastography Primer for the Abdominal Radiologist"](https://pmc.ncbi.nlm.nih.gov/articles/PMC12266967/) | focused ultrasound from the imaging probe | 100-1500 Hz | - |
| [Nightingale 2011, "Acoustic Radiation Force Impulse (ARFI) Imaging: a Review"](https://pmc.ncbi.nlm.nih.gov/articles/PMC3337770/) | impulsive push | broadband | c = sqrt(mu/rho) |
| ["Effect of Frequency and Focal Depth of Push Pulses..."](https://www.jsmcentral.org/assets/articles/fulltext_smjbe-v3-1015.pdf) | 5-10 MHz pushes | - | - |

**Sarvazyan, Urban & Greenleaf (2013)**
- Radiation-force pushes are 50-1000 us long. Tissue responds as if hit by an impulse, so many shear frequencies are excited at once.
- Clinical methods (SSI on SuperSonic Imagine; SWEI on Siemens Acuson) use shear frequencies of **50-1000 Hz**, with speeds of **0.5-12 m/s**.
- Over all methods, shear-wave speeds in tissue span 0.5-100 m/s for frequencies of 1 Hz to 1 MHz.
- Relevance: the 1-10 m/s clinical range belongs to shear waves at Hz-kHz. The MHz value is the ultrasound carrier.

**"Production of acoustic radiation force using ultrasound: methods and applications"**
- Most SWE methods use a single ARF push of **100-800 us**.
- Shear-wave frequency content depends on the focal size, push length and stiffness. Normal liver has lower-frequency content than cirrhotic liver.
- Most clinical scanners report a time-domain group velocity.

**"Shear Wave Elastography Primer for the Abdominal Radiologist"**
- ARF gives a transient force with frequency content of **100-1500 Hz**; mechanical actuators use 30-1000 Hz, typically below 500 Hz.
- ARF displacement amplitudes are **1-20 um**, and penetration is up to about 7 cm.
- The force is usually directed along the beam axis, so the shear wave travels sideways.
- Relevance: realistic displacement amplitude for an ARF-driven sample.

**Nightingale (2011)**
- The shear wavelength is set by the width of the pushed region. The frequency content is broadband and shifts with the stiffness of the material.

**Push-frequency study (JSM)**
- Push pulses typically use 2-5 MHz for deep tissue and 7-15 MHz for superficial tissue; the study tests 5-10 MHz.
- Shear-wave amplitude falls with focal depth.

---

## 3. Recent high-frequency elastography (2020-2024)

| Paper | Frequency | Finding |
|---|---|---|
| ["Ultra-wideband optical coherence elastography from acoustic to ultrasonic frequencies", Nat. Commun. 2023](https://www.nature.com/articles/s41467-023-40625-y) | 100 Hz - 1 MHz | speed and loss both rise with frequency; overdamped waves cannot be measured |
| ["In vivo stiffness measurement of epidermis, dermis, and hypodermis using broadband Rayleigh-wave OCE", 2022](https://arxiv.org/pdf/2201.12258) | 0.1-10 kHz | epidermis about 4 MPa; dermis about 40 kPa; hypodermis about 15 kPa |
| ["Optical micro-elastography with magnetic excitation...", Ultrasonics 2023](https://www.sciencedirect.com/science/article/pii/S0041624X23000975) | 3-20 kHz | a few m/s in polyacrylamide gels |
| ["High frequency ultrasound vibrational shear wave elastography for preclinical research", 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9728510/) | up to 1 kHz | shear waves seen 10 mm from the source in tumours |
| ["Attenuation Measuring Ultrasound Shearwave Elastography... Pancreatic Viscoelasticity" (AMUSE)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7051008/) | 100 Hz | 1.05-1.6 m/s; about 200 Np/m |
| ["Ultrasound Shear Elastography With Expanded Bandwidth (USEWEB)", 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11107799/) | 200-1800 Hz | phase-velocity images of tissue |
| ["Two-Point Frequency Shift (2P-FS) Method..."](https://pmc.ncbi.nlm.nih.gov/articles/PMC7138459/) and ["Improved Two-Point Frequency Shift Power Method..."](https://pmc.ncbi.nlm.nih.gov/articles/PMC9249559/) | ARF band | shear attenuation without a rheological model |
| ["Viscoelastic Characterization of Phantoms ... PVA", ACS Omega](https://pubs.acs.org/doi/full/10.1021/acsomega.3c09224) | ARF band | G = 2.2-17.7 kPa, viscosity 2-7.3 Pa s |

**Ultra-wideband OCE (Nat. Commun. 2023)**
- Optical coherence elastography extended to **1 MHz**. It measures viscoelastic shear moduli of polymers and hydrogels between 100 Hz and 1 MHz.
- Rubber (Ecoflex): storage modulus 50 -> 160 kPa and loss modulus 9 -> 323 kPa over 0.2-50 kHz. Loss exceeds storage above 40 kHz, giving strong attenuation.
- When attenuation per wavenumber exceeds 1 (k_i/k_r > 1), waves are overdamped and their speed cannot be measured.
- Human fingertip skin measured in vivo from 100 Hz to 500 kHz with Rayleigh surface waves. Above 300 kHz, most of the energy sits in the stratum corneum.
- Relevance: the newest data reaching MHz. It shows that at high frequency, loss, not stiffness, limits whether a wave exists at all. No soft-tissue bulk shear speed at 0.75-2 MHz is reported.

**Broadband Rayleigh-wave OCE of skin (2022)**
- Leaky Rayleigh surface waves analysed over 0.1-10 kHz; 4-10 kHz is needed to resolve the thin epidermis.
- Young's modulus: epidermis about **4 MPa** (4-10 kHz), dermis about **40 kPa** and hypodermis about **15 kPa** (0.2-1 kHz).

**Optical micro-elastography with magnetic excitation (2023)**
- Polyacrylamide gels at 20-40%. Usable data reach 9.8-20.2 kHz, depending on concentration.
- Speeds of **a few m/s**. Low-frequency data from mechanical testing and SWE agree with the high-frequency results.
- Below 3 kHz, the storage modulus is about 10x the loss modulus.

**High-frequency vibrational SWE (2022)**
- A mechanical actuator drives shear waves up to **1000 Hz** in mouse tumours, imaged with a 17.8 MHz probe.
- Waves were detected up to 10 mm from the source, with about 1 mm resolution.

**AMUSE, pancreas**
- Measured at 100 Hz.
- Ex vivo pig: phase velocity 1.05-1.33 m/s, group velocity 0.83-1.12 m/s, attenuation 183-210 Np/m.
- Healthy humans: phase velocity 1.53-1.60 m/s, group velocity 1.76-1.91 m/s, attenuation 196-204 Np/m.
- Relevance: an example where phase and group velocity differ, which is also seen in sws2D (crests versus cross-correlation).

**USEWEB (2024)**
- 2D phase-velocity imaging up to **1800 Hz**, with coefficient of variation below 5%.
- Group velocity can be biased in lesions; phase velocity at higher frequency is more accurate.

**2P-FS and 2P-FSP**
- Shear attenuation measured from the spectral shift at two positions, without assuming a material model. Tested on simulations, phantoms and ex vivo pig liver.

**PVA phantoms (ACS Omega)**
- Tunable phantoms: shear modulus **3.3-17.7 kPa**, viscosity **2.6-7.3 Pa s** (Kelvin-Voigt fit). With cryoprotectant: G = 2.17 kPa, viscosity 2.0 Pa s.

---

## 4. Collagen fibril mechanics (sets E and kb in sws2D)

| Paper | Condition | Modulus |
|---|---|---|
| [van der Rijt et al. 2006, Macromol. Biosci. 6:697](https://doi.org/10.1002/mabi.200600063) | tensile, dry / in water | 2-7 GPa / 0.2-0.8 GPa |
| [Yang et al. 2008, Biophys. J. (native and cross-linked fibrils)](https://www.cell.com/AJHG/fulltext/S0006-3495(08)70566-6) | bending, dry / in PBS | 1.0-3.9 GPa / 0.07-0.17 GPa |
| [Grant et al. 2009, "Tuning the Elastic Modulus of Hydrated Collagen Fibrils", Biophys. J.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2784560/) | nanoindentation, hydrated | 2-200 MPa |
| [Eppell et al. 2006, J. R. Soc. Interface 3:117](https://doi.org/10.1098/rsif.2005.0100) (cited in Yang 2008) | tensile, hydrated | 550 MPa |
| ["AFM Nanoindentation Method on Collagen Fibrils", Materials 2022, 15:2477](https://www.mdpi.com/1996-1944/15/7/2477) | review, dry | 0.9-11.5 GPa |
| ["Mechanical properties of collagen fibrils determined by buckling analysis", Acta Biomater. 2022](https://doi.org/10.1016/j.actbio.2022.06.044) | buckling | agrees with nanoindentation |
| ["Nonlinear time-dependent mechanical behavior of mammalian collagen fibrils"](https://pmc.ncbi.nlm.nih.gov/articles/PMC9441475/) | hydrated | 1.2 MPa (transverse) to 0.6 GPa (longitudinal) |
| ["Exploring the Mechanical Properties and Performance of Type-I Collagen at Various Length Scales"](https://pmc.ncbi.nlm.nih.gov/articles/PMC9025246/) | review | depends on hydration, crosslinking, source |

**van der Rijt et al. (2006)**
- Single fibrils glued between glass and an AFM tip.
- Dry (ambient): reversible up to 90 MPa stress, Young's modulus **2-7 GPa** (often quoted as 5 +/- 2 GPa).
- In water: reversible up to about 15 MPa, Young's modulus **0.2-0.8 GPa**.
- Relevance: sws2D uses E = 5 GPa, the dry value. Hydrated fibrils are about 6-25x softer in tension.

**Yang et al. (2008)**
- AFM three-point bending of native and carbodiimide-crosslinked fibrils from bovine Achilles tendon.
- Bending modulus **1.0-3.9 GPa** dry, **0.07-0.17 GPa** in PBS.
- Shear modulus of the fibril 33 MPa dry, **2.9 MPa** in PBS: two orders below the Young's modulus, so fibrils are strongly anisotropic.
- Crosslinking changes the shear modulus but not the bending modulus.
- Relevance: sws2D sets kb from E = 5 GPa. A hydrated bending modulus implies kb about 0.015-0.035 times the current value (estimate).

**Grant et al. (2009)**
- Hydrated fibril modulus can be tuned from **2 to 200 MPa** by salt, pH and ethanol.
- Summarises hydration effects: bending modulus 1-4 GPa -> 70 MPa; tensile 2-7 GPa -> 200-800 MPa; indentation 1-2 GPa -> 1-2 MPa (**2-3 orders of magnitude**).

**Eppell et al. (2006)** (as cited in Yang 2008)
- Hydrated sea-cucumber collagen fibrils, tensile modulus about 550 MPa.

**AFM nanoindentation review (2022)**
- Dry fibril moduli span **0.9-11.5 GPa** across studies; the spread comes from hydration, data processing, probe calibration and the gap/overlap structure.
- Overlap regions about 2.2 GPa, gap regions about 1.2 GPa (one study); 1.1 and 0.9 GPa (another).

**Buckling analysis (2022)**
- Tensile modulus from the buckling wavelength of fibrils on a pre-stretched foil; agrees with nanoindentation.

**Nonlinear time-dependent fibril behaviour**
- Hydrated fibrils are nonlinear and time-dependent; reported moduli range from 1.2 MPa (transverse) to 0.6 GPa (longitudinal).
- Relevance: a single linear E and kb, as in sws2D, is an approximation.

**Type-I collagen progress report**
- Fibril modulus depends on hydration, crosslinking, source and mineralisation. Hydrated fibrils stiffen when stretched.

---

## 5. Modelling ARF loading

| Paper | Method | Push |
|---|---|---|
| [Palmeri et al. 2017, "Guidelines for Finite Element Modeling of ARF-Induced Shear Wave Propagation in Tissue-Mimicking Media"](https://pmc.ncbi.nlm.nih.gov/articles/PMC5310216/) | acoustic field -> body force F = 2 alpha I / c -> FEM | 0.1-0.4 ms push; solve 10-20 ms |
| [Palmeri et al. 2005, "A Finite-Element Method Model of Soft Tissue Response to Impulsive Acoustic Radiation Force"](https://pmc.ncbi.nlm.nih.gov/articles/PMC2818996/) | FEM with F = 2 alpha I / c | 1000 W/cm^2, 45 us at 6.67 MHz |
| ["Modeling of the acoustic radiation force in elastography", JASA 2017](https://doi.org/10.1121/1.4998585) | constant force for a set duration | 200 us = 600 cycles at 3 MHz |
| [Guo et al. 2016, "Quasi-plane shear wave propagation induced by ARF with a focal line region"](https://www.eleceng.adelaide.edu.au/personal/dabbott/publications/ESM_guo2016.pdf) | ABAQUS explicit, about 0.4 mm elements | 300 us push; 10 ms simulated |
| ["Evaluating the Feasibility of ARFI SWEI of the Uterine Cervix With an Intracavity Array: A Simulation Study"](https://pmc.ncbi.nlm.nih.gov/articles/PMC4423534/) | 3D intensity -> nodal point loads | 400-cycle push |

**FEM guidelines (2017)**
- Two steps:
  1. Simulate the ultrasound field with Field II, FOCUS, k-Wave or PZFlex.
  2. Convert it to a body force F = 2 alpha I / c along the beam axis.
- Pushes last a few hundred us, so the acoustic and mechanical parts are simulated separately.
- The tissue response is followed for 10-20 ms after a push shorter than 1 ms (typically 0.1-0.4 ms).
- The model is linear, so forces or displacements can be scaled to realistic magnitudes.
- Relevance: the standard recipe for a realistic push. The force is a smooth push over the focal region, not an oscillation at the ultrasound frequency.

**Palmeri et al. (2005)**
- Radiation force is a body force, |F| = 2 alpha I / c, in the direction of wave propagation. I is the time-averaged intensity, so the force does not oscillate at the carrier frequency.
- Example: peak in-situ intensity 1000 W/cm^2, F/1.3 focus, 45 us (300 cycles at 6.67 MHz), 20 mm focal depth.

**JASA (2017)**
- Force amplitude constant in time for the push duration: 200 us, equal to a 600-period pulse at 3 MHz.

**Guo et al. (2016)**
- 3D ABAQUS model, elements about 0.4 mm. Push of 300 us at t = 0, explicit dynamics for 10 ms.

**Cervix simulation**
- 3D intensity fields converted to nodal point loads for a 400-cycle push.

Relevance to sws2D (estimates from our discussion):
- At 0.75-2 MHz the focus is about 1-1.5 mm wide and several mm long, so a 200 x 100 um network sits entirely inside it.
- Typical force density is about 10^5 N/m^3, giving 1-20 um displacement.
- A 1 ms simulation at the current time step would take about 10^8 steps.

---

## 6. Fluid loading (used earlier for rho and drag)

| Paper | Use |
|---|---|
| [Sader 1998, "Frequency response of cantilever beams immersed in viscous fluids with applications to the atomic force microscope", J. Appl. Phys. 84:64-76](https://doi.org/10.1063/1.368002) | hydrodynamic function for a cylinder in a viscous fluid |

**Sader (1998)**
- Gives the force per length on an oscillating cylinder through a complex hydrodynamic function. Its real part acts as added mass; its imaginary part acts as viscous damping.
- Relevance: used to estimate fluid-loaded `rho` and `drag` for a 0.4 um fibril in water. Both depend on frequency through the boundary-layer thickness sqrt(2 nu / omega). Examples at 20 C (estimates from our discussion): 1 MHz gives rho about 6.6 and drag about 0.88; 2 MHz gives rho about 5.1 and drag about 0.70.
