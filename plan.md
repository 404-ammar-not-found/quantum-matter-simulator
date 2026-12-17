# Atom Simulator: Project Plan

**Version 3, 16 December 2026**

A C++ and Metal program for Mac that computes matter as accurately as a laptop reasonably can, then renders it as film-quality video.

- **Output:** rendered video, plus a live preview window for exploring orbitals
- **Machine:** MacBook, M4 Pro, 24 GB
- **Look:** particles only on black, no glow or overlays, inspired by kavan's [Simulating Atoms in C++](https://www.youtube.com/watch?v=OSAOh4L41Wg)

---

## 1. The rules

1. **One method per system: the best one that fits on this machine.** No fast mode.
2. **Solve once, render many times.** Solvers save results to disk, and the renderer only reads them.
3. **Nothing is final until it has converged.** Run every result at two resolutions. The difference is its numerical error, and it goes in the accompanying documentation.
4. **Every solver must hit a known answer** before its results are rendered.
5. **Physics never depends on graphics.** It builds and tests with no window.

### Compute budget

| Job | Budget |
|---|---|
| Final video render | about 10 minutes |
| Exact solvers (phases 1–3, 7) | seconds to an hour |
| Neural networks and large simulations (phases 4–6) | overnight, saved and reused |

The overnight budget is an assumption. If that's too long, shrink the system size, not the method.

### Best method for each system

| System | Method | Why it's the best choice |
|---|---|---|
| Hydrogen | Dirac equation + nuclear motion + Lamb shift | Matches NIST to about 1 part in 10 million |
| Laser on hydrogen | Full time-dependent Schrödinger equation in spherical channels | No approximation to the atom itself |
| Helium, H₂ | Explicitly correlated wavefunctions | Far more accurate than any neural network for two electrons |
| LiH, then water | Neural network wavefunction | No training data, no fixed basis |
| Liquid water | Equivariant network near CCSD(T) + quantum nuclei | Agrees closely with experiment in published work |
| Argon | *Ab initio* pair and three-body forces + quantum correction | No fitting to experiment |
| Nuclei | AME2026 and NUBASE2026 measured data | No theory beats the measurements |

### Cut from earlier versions

| Cut | Reason |
|---|---|
| Live mode and fast modes | Not needed for video |
| Hartree-Fock and DFT as results | Less accurate. Hartree-Fock stays only as a starting point inside other solvers |
| Lennard-Jones | A fitted toy model |
| Fixed-charge water, molten salt, peptide | No top-accuracy forces that fit this project |
| Binding energy formula | The measured data is better |
| Softened 3D grid for the laser | Wrong by 16–30% |

---

## 2. Phases

| Phase | Build | Needs | Size |
|---|---|---|---|
| 0 | Film renderer | – | L |
| 1 | Exact hydrogen | 0 | M |
| 2 | Laser | 1 | M |
| 3 | Exact helium and H₂ | 0 | L |
| 4 | Neural wavefunction: LiH, then water | 3 | XL |
| 5 | Learned forces and quantum water | 3 | XL |
| 6 | A million argon atoms | 0 | L |
| 7 | Nucleus and tritium | 1 | M |
| 8 | Final film | all | M |

Each phase ends with a finished video. **If the project stopped after phase 3, it would still be a complete and unusually accurate piece of work.**

---

## 3. Tech stack

| Job | Choice |
|---|---|
| Language and build | C++20, CMake, Ninja |
| GPU | Metal through `metal-cpp` |
| Viewfinder window | SDL3 + Dear ImGui |
| Linear algebra | Eigen, with Boost.Multiprecision for high-precision work |
| Neural networks | MLX (C++ API) |
| Video encoding | Apple AVFoundation / VideoToolbox |
| Tests | Catch2 |
| Outside checks | PySCF (Python) |

Metal has no double precision. All solvers that need it run on the CPU, and the GPU handles rendering, neural networks and large particle systems.

```
atom-sim/
├── src/
│   ├── core/       units, constants (CODATA 2022), random numbers, file format
│   ├── hydrogen/   Dirac, time evolution
│   ├── fewbody/    helium, H₂
│   ├── nqs/        neural wavefunctions
│   ├── md/         argon, path integrals, learned forces
│   ├── nuclear/    nuclide data, decay
│   ├── render/     film renderer
│   └── tools/      solve, preview, render
├── shaders/
├── scenes/         one file per shot
├── cache/          solver results
├── data/
└── tests/
```

### Three commands

```bash
solve   scenes/hydrogen_4f.json    # physics → cache/
preview scenes/hydrogen_4f.json    # rough window for choosing the camera path
render  scenes/hydrogen_4f.json    # cache/ → finished video
```

The preview is a viewfinder only. Nothing from it ends up in a video.

---

## 4. Phase 0: Film renderer

**Goal:** a 20-second look around a cloud, at a quality a live app couldn't reach.

### Target

| Setting | Value |
|---|---|
| Resolution | 3840 × 2160 |
| Length | 20 s at 30 fps = 600 frames |
| Budget | 1 second per frame = 10 minutes |
| Master file | ProRes 4444 |
| Sharing copy | 10-bit HEVC |

### How each frame is made

- **Dots:** 100 million or more, each drawn from the exact probability. At 16 bytes each, 100 million take 1.6 GB.
- **Background:** black. No smooth volume, glow, bloom, motion blur or overlays.
- **Large-dot views:** 120,000 samples (600,000 for 2s), opaque shaded spheres of four-pixel radius. Both styles show local density with a wedge cut away. Keep these separate from dense views.
- **Colour:** black → violet → magenta → red → orange → yellow → white, tied to probability density
- **Cutaway:** a clean slice that reveals the inner shells

### Keep the picture honest

- Use one fixed exposure per shot, so brightness changes are always physical
- Document log brightness outside the film
- Document every shot separately with the system, method, energy, error and scale bar
- For phase colouring, use an even-brightness colour wheel, so no phase looks stronger

### Build

- [x] JSON scenes and versioned physics caches
- [ ] Viewfinder with camera keyframes and smooth paths
- [x] Particle-only rendering, dense and large-dot views
- [x] Logarithmic tone mapping and dithering; smooth volume retained for numerical tests only
- [x] H.264 MP4 export with separate same-stem Markdown notes
- [ ] Resume after interruption, with every frame reproducible from its number

### Done when

- [ ] A 4K, 20-second test shot renders in about 10 minutes
- [ ] Doubling the sample count makes no visible difference
- [ ] Rendered brightness along a line matches the true density curve
- [ ] No flicker, banding or crawling noise

If it runs over budget, profile the particle pass and encoder first. Don't lower the resolution.

---

## 5. Phase 1: Exact hydrogen

**Goal:** every orbital up to n = 7, for any nuclear charge, with relativity built in.

### Method

Solve the **radial Dirac equation**. It includes relativity and spin from the start, and gives a four-part wavefunction whose combined density is what we render. Check against the exact formula:

```
E = m·c² / √( 1 + (Zα / (n − δ))² ),    δ = (j+½) − √((j+½)² − (Zα)²)
```

Then add, one at a time:

| Level | 1s binding energy (eV) |
|---|---|
| Schrödinger, fixed nucleus | 13.605693 |
| + moving nucleus | 13.598287 |
| + relativity | 13.598468 |
| + Lamb shift (published value) | 13.598434 |
| **NIST** | **13.59843** |

### Showpiece

For hydrogen, relativity is invisible to the eye. For a uranium nucleus with one electron it isn't: the binding energy rises from 115.2 to 132.3 keV, and the cloud visibly shrinks. Render the two side by side. Use a nucleus of realistic size here, not a point.

### Build

- [x] Radial Dirac energy solver using quintic B-splines and dual kinetic balance ([Shabaev et al.](https://doi.org/10.1103/PhysRevLett.93.130405))
- [x] Extract P and Q and check normalization and small-component probability for all 49 (n, κ) states at Z=1 through n=7. Cache and render the isotropic 2s density in a one-bohr slab.
- [x] Render 3d₃/₂ (mⱼ=1/2) and 4f₇/₂ (mⱼ=7/2) with spin-summed angular distributions. Include a short Markdown note with each movie.
- [x] General Dirac angular CDF for all allowed n, κ, mⱼ through n=7. Numerical finite-sphere uranium comparison and a 7i example exported.
- [ ] Full recoil and radiative corrections. A separate hydrogen 1s spectroscopy check uses reduced mass and a published Lamb shift, not corrected wavefunctions.
- [ ] Exact sampler for dot positions
- [ ] Density evaluation on the GPU from high-resolution radial tables
- [ ] Schrödinger version, for comparison and for phase 2

### Done when

- [ ] Energies match the formula to 10 significant figures across the target range. At Z=1 all 49 radial states through n=7 pass relative errors below 1e-7 (128 cells) and 1e-10 (256 cells). High-Z precision remains open.
- [x] Numerical 2p fine-structure splitting is 10.9496482 GHz
- [x] Uranium's 1s binding energy rounds to 132.3 keV for a point nucleus (132280.45 → 132280.14 eV at 128 → 256 cells; analytic 132279.93 eV). This is not the finite-size film result.
- [ ] Sampled dots reproduce the radial curve within statistical noise

**Video:** "Every orbital of hydrogen", ending with the uranium comparison.

---

## 6. Phase 2: Laser

**Goal:** film an electron being driven between states, then torn away.

### Method

```
ψ(r, t) = Σ_l  u_l(r, t) / r · Y_l0(θ, φ)
```

A laser polarised along z links only neighbouring channels. Each step does half the laser coupling, a full radial step, then the other half.

**Already tested.** A small C prototype gave an energy gap within 0.1% of exact, and moved **99.94%** of the electron from 1s to 2p with a resonant pulse. Being 1% off in frequency cut this to about 17–19%. It ran in about 10 seconds on one ordinary processor core.

### Settings

| | Prototype | Final |
|---|---|---|
| Radial method | Simple grid | B-splines or finite elements |
| Channels (l) | 6 | Increase until nothing changes |
| Box | 100 bohr | 500+ bohr, with an absorbing edge |

Weak resonant pulses need few channels. Strong pulses that rip the electron away may need a hundred.

### Showing movement

Dots follow the probability flow, `v = Im(∇ψ / ψ)`, so they always match the true density. These paths are one way to picture the flow, not proof of where the electron goes.

### Done when

- [x] 1s→2p gap is correct to 6 significant figures (FE-DVR, 20 and 40 cells)
- [x] Total probability is conserved within 1e-10 without the absorber in the tested length-gauge runs
- [ ] A resonant pulse moves over 99.9% to 2p. `build/pulse` gives 99.9105% and 99.9107% at 100 bohr but only 99.7434% at 500 bohr, eight channels, 16,000 steps. At fixed 48 cells, six channels and 16,000 steps, widening the box from 100 to 500 bohr changes transfer from 99.9107% to 99.7434%. Changing six to eight channels at 500 bohr changes the population by less than 7e-9. Check the larger domain at matched radial resolution next.
- [ ] Length and velocity forms of the laser give the same answer

The last test is the strict one. The two forms agree only when the calculation has truly converged.

**Video:** "One electron, one laser". 41 femtoseconds stretched to 20 seconds.

---

## 7. Phase 3: Exact helium and H₂

**Goal:** two-electron systems solved almost perfectly, and a chemical bond filmed as it forms.

### Method

Put the distance between the two electrons directly into the wavefunction, so it captures how they avoid each other.

**Helium (Hylleraas functions):**

```
ψ = e^(−αs) Σ c · s^l · t^(2m) · u^n      s = r₁+r₂,  t = r₂−r₁,  u = r₁₂
```

**Already tested** in Python with 50-digit arithmetic:

| Terms | Energy (hartree) | Error (millionths) | Time |
|---|---|---|---|
| 7 | −2.903423173 | 301 | under 1 s |
| 22 | −2.903709195 | 15 | 0.2 s |
| 50 | −2.903722992 | 1.4 | 1.4 s |
| **95** | **−2.903724244** | **0.13** | **10 s** |
| Exact | −2.903724377 | – | – |

**H₂ (explicitly correlated Gaussians):** the integrals have closed forms, and the widths are optimised numerically. Repeat for about 60 bond lengths to get the full energy curve.

Then solve the nuclear motion on that curve. For full precision, add the published corrections for electrons lagging behind the nuclei, relativity and QED.

### Showpiece

Pin one electron in place and render where the other is likely to be. Move the pinned one, and the cloud shifts away from it. This is **electron correlation**, which most orbital pictures leave out entirely.

### Done when

- [x] Helium energy is within 1e-9 hartree of −2.903724377 (525 terms at α=3: −2.903724376878 Ha). Both conditional films exported.
- [ ] H₂ energy is within 1e-8 hartree of −1.174475931 at 1.4011 bohr. Pivoted ECG trial basis, 3072 terms: −1.17447554587 Ha (3.85e-7 short). Optimize nonlinear parameters before generating the curve.
- [ ] H₂ pulled far apart gives exactly −1
- [ ] The 0→1 vibration is within 1 cm⁻¹ of the measured 4161.17, once corrections are added
- [ ] With the published corrections, the dissociation energy is close to 36,118.07 cm⁻¹

**Videos:** "Two electrons avoiding each other" and "A bond forming".

---

## 8. Phase 4: Neural wavefunction

**Goal:** solve molecules with more electrons, with no training data at all.

A network takes every electron's position and returns the wavefunction. It learns only by lowering the energy. Because it works by sampling electron positions, **the dots on screen are the calculation itself**.

### Method

- Attention-based network in the style of Psiformer or LapNet
- Forward Laplacian for fast second derivatives
- Built-in correct behaviour where particles meet
- A second-order optimiser (KFAC or a modern equivalent)
- Energies reported with statistical error bars

### Order

| System | Electrons | Purpose |
|---|---|---|
| He, H₂ | 2 | Check against the exact answers from phase 3 |
| LiH | 4 | First real result. Reference: −8.07055 hartree |
| Water | 10 | Stretch. Benchmark speed before committing to it |

For scale, an early paper trained systems up to LiH's size in minutes to a few hours on one 2017 graphics card. Larger molecules can take thousands of GPU hours, so stop at water.

MLX works in single precision on the GPU. Check final energies by re-evaluating a batch of samples in double precision on the CPU.

### Done when

- [ ] He and H₂ are within 0.1 millihartree of phase 3
- [ ] LiH is within 1 millihartree of the reference
- [ ] Error bars shrink at the expected rate with more samples
- [ ] Two separate training runs agree

**Video:** "A network learns a molecule", from random noise to a finished bond.

---

## 9. Phase 5: Learned forces and quantum water

**Goal:** liquid water where both the forces and the nuclei are treated quantum mechanically.

### Step 1: H₂, end to end

Train a tiny network on the phase 3 curve and run the molecule with it. The answer is already known, so this tests the whole chain from solver to network to motion.

### Step 2: Water forces

- **Training data:** published near-CCSD(T) water data or MB-pol energies. Check the licence and cite it.
- **Own check:** CCSD(T) calculations on single molecules and pairs with PySCF, extrapolated to a complete basis
- **Network:** equivariant message passing in the style of MACE
- **Long-range electrostatics included.** Short-range networks can get water surfaces badly wrong.
- **Predict energy, then take its derivative for forces.** Predicting forces directly can make simulations unstable.

### Step 3: Quantum nuclei

Hydrogen is too light to treat as a point. H₂'s zero-point energy is about 0.27 eV, roughly ten times room-temperature thermal energy. Use **path-integral molecular dynamics**, where each atom becomes a ring of linked copies. On screen, every hydrogen appears as a small shimmering cloud, and that's physically meaningful.

| Setting | Target |
|---|---|
| Molecules | 64 to develop, 256 final |
| Copies per atom | 32, checked against 64 |
| Time step | 0.5 fs or less |
| Run | Overnight, length set by benchmark |

### Done when

- [ ] Path integrals reproduce the exact quantum harmonic oscillator. Normal-mode thermal variance and reversible free-spring propagation tested; sampling and interactions still open.
- [ ] Force error is below 20 meV/Å on simulations held out of training. Initial MLX cluster fits only: 2B/3B validation energy RMSE 1.03421/0.394825 mHa. See [training recipe](datasets/README.md#optional-cluster-training-not-needed-for-rendering).
- [ ] Energy doesn't drift in a classical test run
- [ ] Oxygen–oxygen peak position and height match X-ray data within its error
- [ ] Results hold for a larger box and more copies

**Video:** "Inside liquid water".

---

## 10. Phase 6: A million argon atoms

**Goal:** real argon melting, using forces calculated only from quantum mechanics.

### Forces

- **Pairs:** Patkowski–Szalewicz *ab initio* potential
- **Triplets:** non-additive three-body potential from coupled-cluster calculations, reaching CCSDT(Q)
- **Nuclei:** Feynman–Hibbs quantum correction

Published work treats this combination as the standard for high-accuracy argon.

### Cost

Triplets dominate, with very roughly a billion per step for a million atoms. Build and validate at 10,000 atoms, then 100,000. Go to a million only if the benchmark says it fits in a night. A correct 100,000 beats an approximate million.

### Build

- [ ] CPU reference version in double precision. Nonadditive Ar₃ energy matches the authors’ Fortran routine on six triangles to <1e-15 Ha. Pair potential, forces and quantum corrections still open.
- [ ] Metal version, with accumulated forces protected against rounding error
- [ ] Solid–liquid boundary simulation for the melting point

### Done when

- [ ] Two-atom and three-atom energies match the published tables
- [ ] Energy shows no steady drift
- [ ] Melting point is within 1 K of the measured 83.8 K
- [ ] Results don't change with a longer cutoff

**Video:** "A crystal melts". Colour shows how ordered each atom's surroundings are.

---

## 11. Phase 7: Nucleus and tritium

### Nuclide data

Use **AME2026** for masses and **NUBASE2026** for half-lives and decay modes. Both replace the 2020 editions. Solve decay chains with the exact Bateman equations in high precision, and draw individual random decays on top. Draw nuclei from measured charge radii, not as clusters of coloured balls.

### Tritium demo

A tritium nucleus decays into helium-3, and its charge jumps from 1 to 2. The electron cloud is suddenly the wrong shape and starts to ring.

| Electron ends up | Probability |
|---|---|
| 1s | 70.23% (exactly 512/729) |
| 2s | 25.00% |
| Other bound states | 2.1% |
| Escapes | 2.6% |

This treats the charge jump as instant and leaves out the departing beta electron and the nuclear recoil. It's for a single atom. The T₂ molecules used in real experiments behave differently, with about 57% ending in the electronic ground state.

### Done when

- [x] Uranium-238 ends at lead-206 after 8 alpha and 6 beta decays (NUBASE majority isotope path only; unit-branch Bateman populations tested at 256/512 bits; isomer feeding and minor branches still open)
- [x] Nickel-62 has the highest binding energy per nucleon among measured AME2026 entries (8794.5480 keV)
- [ ] The phase 2 solver reproduces the tritium table to 4 significant figures
- [x] Populations stay constant after the jump: maximum drift 4.2e-15. Tritium films exported, 48/96 cells; finite-box escape probability still needs continuum convergence.

**Videos:** "Four billion years of uranium" and "The atom that changes element".

---

## 12. Phase 8: The final film

One continuous shot: melting crystal → liquid water → one molecule → its electrons → the nucleus → a decay that sends a ripple back out.

- The scales differ by about a million times, so each handover is a designed transition between separate simulations. Say so in the credits.
- Render each section separately, at about 10 minutes per 20 seconds
- Publish it with a table of every result, its error and its reference

---

## 13. Working with AI

1. Write the test first, using the numbers in this plan.
2. Check the expected value against a second source.
3. Ask for one module at a time.
4. Never loosen a test to make it pass.
5. Run the convergence check. A wrong solver can match one number by luck, but rarely converges to it.
6. Make sure you can explain it, then commit.

### AGENTS.md

```
- C++20. Solvers must not include rendering code.
- Atomic units inside solvers. State units in comments.
- Double or higher precision on the CPU. Float only on the GPU.
- Never weaken a test or tolerance without asking.
- Never hard-code an expected answer in a solver.
- Never swap in a cheaper method. If the best one is too slow, stop and report timings.
- Every result file stores its method, settings, error estimate and code version.
- Cite a reference for every physics formula.
```

---

## 14. Main risks

| Risk | Plan |
|---|---|
| Renders run over 10 minutes | Profile scattering and video encoding before changing quality |
| High-precision integrals go unstable | Use more digits. They're cheap at this size |
| H₂ Gaussian optimisation is slow | Accept 1e-7 hartree first, then refine |
| Neural wavefunction won't converge | Test on He and H₂, where the answer is exact |
| Water network isn't accurate enough | Use a published trained model as a benchmark, and find where ours differs |
| A million argon atoms is too slow | Use 100,000 |
| The project is too big | Every phase is a finished video |

---

## 15. Order of work

**[Reference data](datasets/README.md):** Imported 70,997 water dimers and 45,332 trimers from the MB-pol(PIFS) training sets, the Ar₃ fit parameters and both AMDC 2026 tables. Still needed: independent liquid-water forces, Patkowski–Szalewicz Ar₂ coefficients, argon validation tables and nuclear charge radii. No dataset alone validates a dynamics model.

1. **Phase 0 with a simple 1s cloud:** gets the full pipeline working
2. **Phase 1:** first finished video
3. **Phase 2**
4. **Phase 7, tritium only:** reuses phase 2 almost for free
5. **Phase 3**
6. **Phase 5, step 1:** H₂ end to end
7. **Phase 6**
8. **Phase 4**
9. **Rest of phases 5 and 7**
10. **Phase 8**

### First session

- [x] Verify Command Line Tools, CMake and Ninja (already installed)
- [x] Create the repository with this plan and `AGENTS.md`
- [x] Render one still image of a 1s cloud, with no window
- [x] Check projected linear brightness against independent quadrature of the exact density
- [x] Animate the orthographic field of view and export 5 seconds of 1080p video
- [x] Time it, and estimate the 4K cost

**Phase 0 baseline (M4 Pro, Release):** 150 frames at 1080p in 2.49 s; 30 frames at 4K in 1.88 s. That projects to about 38 s for 600 frames **for the volume pass and export only**. Includes first-frame PNG and ProRes 4444 from 8-bit BGRA. No dots, bloom, lens sampling or motion blur yet. See README for reproduction steps.

**Earlier hybrid 1080p films (superseded):** 100 million 3D samples, four shutter samples, bloom and H.264 export. The 1s push-in rendered 150 frames in 32.71 s; 2p side-to-end rendered 240 frames in 51.73 s. Both are analytic Schrödinger fixtures. Rebenchmark at 4K before projecting final cost.

**Earlier hybrid benchmark:** 100 million fixed samples, 78% dots and 22% volume before log mapping. 150 frames at 1080p in 6.70 s; 30 frames at 4K in 3.54 s (~71 s projected for 600 frames). Excludes one-time sampling and shader compilation. The million-sample test checks mass, projected second moment, central probability and repeatability. Visual convergence at double the dot count remains to be checked.

The 257-point central line test measures the integral through the cloud, before log colour. Doubling radial intervals (8,192 → 16,384) and midpoint steps per half-ray (256 → 512) reduced maximum absolute error from 2.07×10⁻⁴ to 5.20×10⁻⁵ bohr⁻².

---

## 16. How the numbers were checked

**Computed for this plan:** hydrogen and uranium energies, fine structure, softened-grid errors, the laser prototype, the helium table, tritium probabilities, and H₂ zero-point energy.

**From published sources:** exact H₂ energy, LiH reference, NIST hydrogen value, H₂ dissociation energy, T₂ figure, and claims about recent methods.

**From general knowledge, so confirm before writing the test:** exact helium energy, measured H₂ vibration, argon's melting point, the uranium-238 path and nickel-62.

**Estimates, not measurements:** all Mac performance targets except the first-session benchmarks above. Benchmark each phase early.

---

## 17. Sources

- **Constants and hydrogen:** [CODATA 2022](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf), [NIST hydrogen](https://pml.nist.gov/PhysRefData/Handbook/Tables/hydrogentable1.htm)
- **H₂:** [Pachucki, energy curve](https://arxiv.org/pdf/1007.0322), [Sims and Hagstrom](https://www.nist.gov/publications/high-precision-variational-calculations-born-oppenheimer-energies-ground-state-hydrogen), [dissociation energy](https://arxiv.org/pdf/1909.01985)
- **Neural wavefunctions:** [PauliNet](https://arxiv.org/pdf/1909.08423), [Psiformer](https://pdf.arxiv.org/pdf/2211.13672), [Forward Laplacian and LapNet](https://arxiv.org/pdf/2307.08214), [LAVA](https://arxiv.org/html/2508.02570v1), [all-particle, with LiH reference](https://arxiv.org/pdf/2612.13348)
- **Water:** [CCSD(T) with Δ-learning](https://arxiv.org/html/2508.13391), [NEP-MB-pol](https://www.nature.com/articles/s41524-025-01777-1), [long-range problems](https://arxiv.org/pdf/2603.04228), [direct-force problems](https://arxiv.org/html/2412.11569v5)
- **Argon:** [three-body potential](https://pubs.acs.org/doi/10.1021/jp4018579), [review of *ab initio* fluids](https://arxiv.org/pdf/2304.14308)
- **Nuclei:** [AME2026 files](https://www.anl.gov/phy/atomic-mass-data-resources), [NUBASE2026](https://cpc.ihep.ac.cn/article/doi/10.1088/1674-1137/aebced), [T₂ decay](https://arxiv.org/pdf/1806.00369)