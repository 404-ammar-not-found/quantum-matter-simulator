# Quantum matter simulator

## Abstract

How much does the spatial distribution of an electron change when the model accounts for relativity or for the position of a second electron? In hydrogen-like uranium-238, the Dirac equation gives a mean 1s radius 17.1% smaller than the Schrödinger equation for the same nuclear charge distribution. In neutral helium, conditioning on the position of one electron 0.8 bohr from the nucleus displaces the mean position of the other by 0.073 bohr in the opposite direction.

The project uses atomic systems with known analytical solutions to test numerical predictions for more complex systems. Its time-dependent calculations follow the electronic response to tritium decay and the excitation of hydrogen by a resonant pulse. Separate studies examine how accurately a fitted potential reproduces three-body interactions in argon and how well neural networks predict interaction energies in water clusters.

[Download the 21 films and viewing notes](https://github.com/404-ammar-not-found/quantum-matter-simulator/releases/tag/v0.2.0) · [Recreate the 19 electron movies and 2 water comparisons](docs/renders.md) · [Project plan and references](plan.md) · [Data sources and licences](datasets/README.md)

## Relativistic contraction and the hydrogen spectrum

The [uranium comparison](output/uranium/1s-relativistic-contraction.md) isolates the effect of the electronic Hamiltonian. Both calculations describe a single electron bound to a fixed, uniformly charged sphere with a root-mean-square charge radius of 5.8571 fm. The two images use the same spatial and colour scales.

| Ground-state quantity | Schrödinger | Dirac |
|---|---:|---:|
| 1s binding energy | 115.143 keV | 132.081 keV |
| Mean radius relative to the Schrödinger value | 1.000 | 0.829 |
| Change in binding energy on doubling the grid resolution | 2.5 × 10⁻⁸ eV | 8.9 × 10⁻⁸ eV |

Relativistic contraction accompanies an increase of 16.938 keV in the binding energy. The small changes under grid refinement measure numerical sensitivity within the chosen nuclear model. They give no estimate of the corrections due to nuclear recoil or quantum electrodynamics, both of which the comparison omits.

For hydrogen, the analytical Dirac spectrum of a point proton provides a separate test. The radial solver uses quintic B-splines with [dual kinetic balance](https://doi.org/10.1103/PhysRevLett.93.130405). Across all 49 allowed pairs of principal and Dirac angular quantum numbers through *n* = 7, relative binding energy errors were below 10⁻⁷ on a 128-cell grid and below 10⁻¹⁰ on a 256-cell grid. The calculated 2p fine-structure interval was 10.9496482 GHz. The hydrogen error bound does not extend to high nuclear charge.

The [2s section](output/hydrogen/2s-radial-slice.md) and [7i angular distribution](output/hydrogen/7i-latitude-bands.md) illustrate two distinct features of the wavefunction. Cutting open the 2s state reveals a radial minimum near two bohr that the outer shell would otherwise hide. In the 7i state, the bands of high probability arise from the angular dependence of the spinor.

## Electron correlation in helium and molecular hydrogen

The helium ground state has spherical symmetry. Its one-electron density therefore gives no preferred direction for the displacement caused by electron repulsion. The [conditional density](output/helium/conditional-electron.md) reveals that displacement by fixing the position of the first electron at $\mathbf R$ and asking where the second is likely to be found:

$$
\rho(\mathbf r\mid\mathbf R) =
\frac{|\Psi(\mathbf R,\mathbf r)|^2}
{\int |\Psi(\mathbf R,\mathbf r')|^2\,\mathrm d^3r'}.
$$

The Hylleraas expansion includes the interelectronic separation explicitly. With 525 basis functions, the non-relativistic ground-state energy for a fixed nucleus was −2.903724376878 hartree. Increasing the basis from 372 to 525 functions lowered the energy by 2.96 × 10⁻¹⁰ hartree. Refining both the basis and the sampling grid changed the conditional mean displacement by 1.6 × 10⁻⁵ bohr.

For H₂ at an internuclear separation of 1.4011 bohr, a variational calculation with 3,072 explicitly correlated Gaussian trial functions gave −1.17447554587 hartree. This lies 3.85 × 10⁻⁷ hartree above the [Born–Oppenheimer reference energy](https://arxiv.org/abs/1007.0322) of −1.174475931 hartree. The result at this separation falls short of the 10⁻⁸ hartree target for the molecular potential curve.

## Electronic dynamics

### The first 387 attoseconds after tritium decay

In the sudden approximation, the nuclear charge changes from +1 to +2 before the atomic electron can adjust. The initial tritium 1s wavefunction is therefore a superposition of eigenstates of the helium-3 ion. The calculated ground-state probability was 70.2332%, in agreement with the analytical overlap probability of 512/729. A further 25.0000% occupied the 2s state.

The [radial distribution](output/tritium/electron-after-decay.md) contracts and expands as the relative phases of these states evolve. The largest change in any energy population was 4.2 × 10⁻¹⁵. Doubling the radial grid resolution in a 240-bohr box changed the median radius by at most 0.00595 bohr. The calculation describes isolated atomic tritium and neglects recoil and the interaction with the emitted beta electron.

### Resonant excitation of hydrogen

The laser calculation illustrates why conservation of probability alone is insufficient to establish convergence. The length-gauge propagation conserved the norm to within 10⁻¹⁰, yet the final 2p population depended on the radial domain.

| Outer radius | Radial cells | Angular channels | Time steps | Final 2p population |
|---:|---:|---:|---:|---:|
| 100 bohr | 48 | 6 | 16,000 | 99.9107% |
| 500 bohr | 48 | 6 | 16,000 | 99.7434% |
| 500 bohr | 48 | 8 | 16,000 | 99.7434% |

Adding two angular channels changed the population by less than 7 × 10⁻⁹. Enlarging the box at fixed cell count also changed the radial spacing, so these calculations cannot distinguish a boundary effect from a discretisation error. The larger box gave a transfer below the 99.9% target.

## Many-body interactions in water and argon

Two neural networks fitted the two-body and three-body contributions to the interaction energy of water clusters using the [MB-pol(PIFS) data of Zhu and Paesani](https://doi.org/10.1021/acs.jctc.5c00407). Every tenth configuration was reserved for validation. The root-mean-square errors below are in millihartree (mHa). The baseline assigns zero energy to every configuration.

| Energy contribution | Total geometries | Validation geometries | Baseline RMSE | Network RMSE |
|---|---:|---:|---:|---:|
| [Dimer, two-body](output/water/dimer-energy-comparison.md) | 70,997 | 7,100 | 6.17109 | 1.03421 |
| [Trimer, three-body](output/water/trimer-energy-comparison.md) | 45,332 | 4,534 | 1.19925 | 0.394825 |

Both networks reduced the average error but sometimes predicted the wrong sign. For dimer geometry 70,430, the reference contribution was +0.85772 mHa and the prediction was −0.48615 mHa. The films show the same nuclei on both sides, with oxygen colour indicating the reference energy on the left and the prediction on the right. These tests assess cluster energies. They do not establish force accuracy or the thermodynamic properties of liquid water.

For argon, the C++ implementation of the [Cencek *et al.* non-additive three-body potential](https://doi.org/10.1021/jp4018579) agreed with the authors' Fortran routine to within 2.82 × 10⁻¹⁸ hartree across six geometries, including a collinear arrangement. This tests the implementation against the original fit. A calculation of bulk argon also requires the pair potential and forces.

## Nuclear binding and radioactive decay

Among the measured entries in AME2026, nickel-62 had the largest binding energy per nucleon, 8.794548 MeV. The NUBASE2026 majority decay path from uranium-238 to lead-206 comprised eight alpha and six beta-minus decays.

For an initially pure uranium-238 sample, the Bateman equations give a lead-206 fraction of 49.9964% after one parent half-life of 4.469 billion years. Half of the original uranium remains. The small difference between the uranium and lead fractions accounts for nuclei still in intermediate states. This calculation assigns unit probability to the dominant branch at each step and omits minor branches and feeding through metastable protactinium-234.

## Interpreting the electron films

Each dot samples a possible position of one electron. The dense views use 100 million single-pixel samples per cloud. The large-dot views use 120,000 samples per cloud, or 600,000 for the 2s state, drawn as shaded spheres of radius four pixels. In both, dots are opaque and colour represents the local probability density on a logarithmic scale, from violet through red and yellow to white. A 180° wedge is removed from the upper half of each atom to expose the interior. Helium instead loses the half nearest the camera, because a cut on one side could be mistaken for its small electron displacement. The dense views thin out samples below a tenth of the white point, where colour rather than dot count conveys the density. Empty pixels are black before H.264 compression. The renderer adds no glow, continuous volume, motion blur or overlays. Smooth projections provide a numerical check only.

In the stationary states the sample positions remain fixed as the camera moves. For example, the [2p lobes](output/hydrogen/2p-side-to-end.md) line up after a 90° turn. In the tritium film the camera stays fixed and each dot retains its rank in the evolving radial probability distribution. The resulting paths have no interpretation as measured electron trajectories.

The [film renderer](plan.md) uses analytical Schrödinger densities for hydrogen 1s and 2p (*m* = 0), and numerical Dirac spinors for 2s, 3d, 4f and 7i. The latter calculations store both radial components P and Q and their combined density on a uniform grid. The sample at the origin has zero radial sampling weight. Its stored value is a placeholder. Scenes use `cut_degrees` to set the width of the cutaway.

## Reproducibility

Licence exception: `src/md/argon.cpp` adapts the authors' Ar₃ supplement under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), not the project licence. See the [data notes](datasets/README.md#argon) before using or redistributing the evaluator.

<details>
<summary>Build commands, scene settings and numerical checks</summary>

### First render (Mac with Metal)

From the repository root, with Apple Command Line Tools and Homebrew dependencies installed (`brew install cmake ninja gmp mpfr`):

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build -V
build/solve scenes/hydrogen_1s.json
build/render scenes/hydrogen_1s.json
open output/hydrogen/1s-push-in.mp4

build/solve scenes/hydrogen_2p.json
build/render scenes/hydrogen_2p.json
open output/hydrogen/2p-side-to-end.mp4

build/solve scenes/hydrogen_2s.json
build/render scenes/hydrogen_2s.json
build/render scenes/hydrogen_2s_large_dots.json
open output/hydrogen/2s-radial-slice.mp4
```

The first configure downloads pinned Catch2 sources. For a CPU-only test run, build `--target physics_tests` and run `build/physics_tests`. The projection test needs a Metal device. The Objective-C++ bridge compiles `shaders/cloud.metal` at runtime.

`solve` writes the physics cache under `cache/`. Rerun it after changing any physics or sampling grid settings, including the tritium frame count. Dense and large-dot styles share the same cache.

### Video library

Each render writes a short `.md` next to its movie. Refresh just the note with `build/render scenes/hydrogen_3d.json --notes-only` after solving and rendering. The notes are tracked separately from the local movies.

```sh
for shot in hydrogen_3d hydrogen_4f hydrogen_7i uranium_1s tritium helium; do
  build/solve "scenes/${shot}.json" &&
  build/render "scenes/${shot}.json" &&
  build/render "scenes/${shot}_large_dots.json" || break
done
```

Keep one movie per distinct shot under `output/<system>/<shot>.mp4`. Set `shot` in the scene to describe the subject and view, e.g. `1s-push-in` or `1s-cutaway`. A new view gets a new name; resolution, timing and quality changes keep the same name. The renderer creates the directory and replaces the movie only after a successful export. No automatic stills.

An optional second argument overrides the destination. Use a temporary path under `build/` for benchmarks or specify `.mov` for an explicitly requested ProRes master.

Numeric settings in `scenes/hydrogen_1s.json` use positive integers. To repeat the short 4K benchmark, copy the scene, set width to 3840, height to 2160 and frames to 30, then render with an explicit destination under `build/` so the benchmark doesn't replace the full shot. Timings cover the frame loop through encoder finalisation, not startup.

### Published datasets

Review [sources and licence restrictions](datasets/README.md), especially the noncommercial argon supplement. From the project root:

```sh
python3 datasets/fetch.py
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --target check_data
build/check_data
```

The C++ readers are in `src/data/reference.hpp`. Downloads are optional and are never triggered by the solver or renderer.

### Scientific checks

- `build/pulse` runs six length-gauge hydrogen checks varying the time step, radial cells, box and angular channels. The larger box falls below the transfer target.
- `build/helium 3 14 16` runs the 372- and 525-term Hylleraas benchmarks with GMP arithmetic.
- `build/h2` reports the energy error versus basis size. It is not yet a converged potential curve.
- Use `scenes/hydrogen_7i.json` as the template for a stationary Dirac state. Specify `n` from 1 to 7, signed nonzero `kappa` and odd `twice_mj`. Allowed values satisfy |κ| ≤ n, κ ≠ n and |2mⱼ| < 2|κ|. Choose a new shot name. The ±mⱼ pair has identical spin-summed probability.

Render the large-dot views from the corresponding dense-scene caches:

```sh
build/render scenes/hydrogen_1s_large_dots.json
build/render scenes/hydrogen_2p_large_dots.json
```

</details>
