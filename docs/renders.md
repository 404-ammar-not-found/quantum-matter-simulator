# Recreate the particle movies

Run these commands from the repository root on a Mac with Metal. The reference machine is an M4 Pro with 24 GB unified memory. The encoder and decoder use AVFoundation; this is not a Linux or headless CI rendering recipe. The nine electron scenes need no external research datasets or MLX. The full run also includes the two water comparisons and the research benchmarks.

## Recreate all simulations and 21 films

With Apple Command Line Tools, Homebrew and Python 3 available on Apple Silicon, review the [dataset licences](../datasets/README.md) before running the full suite. The argon supplement is restricted to non-commercial use.

```sh
brew install cmake ninja gmp mpfr uv
./recreate.sh
```

The script fetches missing datasets, verifies their checksums and installs the pinned MLX packages in `build/water-env/`. The first run needs internet access. It configures a Release build and runs the dataset, physics and Metal checks, including the argon and decay calculations. It then runs the helium, H₂ and laser benchmarks, retrains the two water models, exports validation examples and solves the ten electron scenes. Calculations without a corresponding film produce numerical results in `build/reproduction/`.

The full run replaces the generated checkpoints, caches, films and companion notes. It renders sequentially, then decodes all 21 MP4s. A successful run ends with `Verified 21 films and their notes.` This checks playback and the links in the notes. It does not imply that every research accuracy target has been reached.

| Command | Scope |
|---|---|
| `./recreate.sh simulate` | Repeat the calculations and training without writing films or notes. |
| `./recreate.sh render` | Use the existing `build/render` and caches to regenerate all films and notes, then verify them. |
| `./recreate.sh verify` | Check the existing films and notes without building or writing outputs. |

If a command fails, the script stops and names the stage. After an encoder failure you can run `./recreate.sh render` without repeating training.

## First build

Install Apple Command Line Tools with `xcode-select --install` if missing. Once installation finishes, with Homebrew available:

```sh
brew install cmake ninja gmp mpfr
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

First configuration needs network access for the pinned Catch2 source. Build from the current checkout: the Metal shader path is set at configure time. If you moved the project, configure a fresh build directory. The physics tests run on CPU; projection needs a Metal device. Dataset checks are optional and only registered if [research data](../datasets/README.md) were fetched before configuring.

## All 18 electron movies

```sh
bash scripts/renders.sh all
```

This **replaces existing movies and notes** at their canonical paths. It runs nine independent solves and two sequential renders per solve. It does not download data or depend on previous caches. `cache/` holds generated JSON, not video frames. Run sequentially: 100 million positions alone take 1.6 GB per cloud; uranium uses two clouds. Raw videos and caches are ignored by Git. Keep the scenes, shaders, code and notes to reproduce them.

The last step uses Swift and AVFoundation to decode every frame. It checks H.264, dimensions, frame count, presentation timestamps, duration, the matching Markdown link, and sampled pixel brightness at the beginning, middle and end. A successful run prints 18 `Verified` lines. This detects dark or incomplete exports, not incorrect physics or subtle visual differences. The sampler is deterministic; Apple encoder and GPU versions can change compressed bytes.

```sh
bash scripts/renders.sh verify                 # existing files only; no solve
bash scripts/renders.sh all hydrogen_7i helium # only these four movies
bash scripts/renders.sh notes tritium          # regenerate both notes and verify
open output/hydrogen/7i-latitude-bands.mp4
```

## Scene index

Each stem maps to `scenes/<stem>.json` and `scenes/<stem>_large_dots.json`. Each output below is relative to `output/`. Append `.mp4` and `.md` for dense, or `-large-dots.mp4` and `-large-dots.md` for the second style.

| Stem | Output stem | Frames / seconds | What changes |
|---|---|---:|---|
| `hydrogen_1s` | `hydrogen/1s-push-in` | 150 / 5 | Camera approaches analytic 1s |
| `hydrogen_2p` | `hydrogen/2p-side-to-end` | 240 / 8 | Rotates analytic 2p into end view |
| `hydrogen_2s` | `hydrogen/2s-radial-slice` | 180 / 6 | Camera approaches numerical Dirac 2s, cut open |
| `hydrogen_3d` | `hydrogen/3d-polar-view` | 240 / 8 | Dirac angular distribution |
| `hydrogen_4f` | `hydrogen/4f-equatorial-ring` | 240 / 8 | Equatorial concentration |
| `hydrogen_7i` | `hydrogen/7i-latitude-bands` | 240 / 8 | High angular momentum bands |
| `uranium_1s` | `uranium/1s-relativistic-contraction` | 180 / 6 | Schrödinger left, Dirac right, same nuclear model |
| `tritium` | `tritium/electron-after-decay` | 240 / 8 | Electron probability after the nuclear charge jump, not the decay waiting time |
| `helium` | `helium/conditional-electron` | 240 / 8 | Camera rotates around a conditional probability cloud |

All shipped scenes are 1920×1080 at 30 fps. Dense uses 100 million opaque single-pixel samples per cloud, thinned in the faint tail. Large dots are opaque, hard-edged shaded spheres of four-pixel radius: 120,000 samples per cloud, except 600,000 for 2s. Colour shows local density. `cut_degrees` removes a wedge from the upper half of the atom; helium instead loses the half nearest the camera, so the cut cannot be mistaken for the electron shift. Black background, no overlays. Each `.md` explains the physical scale and interpretation. Samples are not measured trajectories.

## Orbit film and live preview

`scenes/hydrogen_4f_orbit.json` circles the Schrödinger 4f, m = ±1 orbital with a notch cut from its upper half. Change `n`, `l`, `m`, `tilt_degrees`, `orbit_degrees` or `cut_degrees` for another view, and give it a new `shot` name.

```sh
build/solve scenes/hydrogen_4f_orbit.json
build/render scenes/hydrogen_4f_orbit.json
build/preview                         # live window: drag, zoom, cut, peel, change orbital
build/preview scenes/hydrogen_3d.json # the same for a solved hydrogen or helium scene
```

## Two water network comparisons

These additional scenes require the [water data and optional MLX trainer](../datasets/README.md#optional-cluster-training-not-needed-for-rendering). Follow that recipe first, including training if the two checkpoints are missing. They are separate from the 18 electron movies because each dot represents one nucleus, not a probability sample.

~~~sh
python3 datasets/fetch.py --offline
build/train_water --export-validation
build/render scenes/water_2b.json
build/render scenes/water_3b.json
xcrun swift -O -suppress-warnings scripts/verify.swift scenes/water_2b.json scenes/water_3b.json
~~~

The export rereads both saved checkpoints, checks the full held-out RMSE against checkpoint metadata and caches four actual examples at absolute-error percentiles 10, 50, 90 and 99. The two 12-second videos in `output/water/` encode the energy sign and magnitude by oxygen colour (reference left, prediction right). Read the matching Markdown tables for exact values. They are not liquid-water trajectories.

## Manual workflow and recovery

```sh
build/solve scenes/hydrogen_3d.json
build/render scenes/hydrogen_3d.json
build/render scenes/hydrogen_3d_large_dots.json
bash scripts/renders.sh verify hydrogen_3d
```

- `solve` prints the cache path. Rerun it after physics, solver, quantum-number or radial-grid changes. The tritium cache also depends on `frames`. Keep both scene files identical in physics settings. `render` alone suffices for a new camera, playback rate, resolution or dot style.
- `build/render scenes/hydrogen_3d.json --notes-only` refreshes one note using the existing cache and movie. For experiments use `build/render scenes/hydrogen_3d.json build/preview.mp4` so you do not replace a canonical shot.
- For `Invalid cache` or a missing angular CDF, rerun the matching solve using the same build. If interrupted, rerun just the affected stems; there is no mid-movie resume. A failed encode does not replace the old movie. If verification fails, inspect the named file and rerender that stem. Do not reduce samples or solver precision to bypass a failure.
