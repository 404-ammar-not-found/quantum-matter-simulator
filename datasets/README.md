# Published reference inputs

From the project root, run `python3 datasets/fetch.py` (Python 3 and curl), then configure CMake and build `check_data`. Run `python3 datasets/fetch.py --offline` to verify file integrity and `build/check_data` to check the imported values. The two checks are registered with CTest when the data are present at configure time. No automatic network calls during tests. Files in `raw/` are local, not covered by the project license. `sources.json` pins URLs and SHA-256 hashes; review any upstream corrections before updating pins. The hashes check reproducibility, not independent scientific accuracy.

## Water

X. Zhu and F. Paesani, [JCTC 21, 6950–6963 (2025)](https://doi.org/10.1021/acs.jctc.5c00407), [Paesani Lab data repository](https://github.com/paesanilab/Data_Repository/tree/8da5387394b372a4f46bb4de67c7a6068f4483f8/MB-pol_PIFS), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The supplied README specifies filtered 2B and original 3B for MB-pol(PIFS). The raw files are unchanged. `reference::water` converts coordinates from Å to bohr and both energy columns from kcal/mol to hartree, using the [MB-Fit training convention](https://github.com/paesanilab/many-body_reference_energies#contents): binding then n-body. Use the latter for the respective many-body fit. These are training clusters, not independent validation frames, forces, or the [NEP-MB-pol liquid dataset](https://doi.org/10.5281/zenodo.15033656).

### Optional cluster training (not needed for rendering)

On Apple Silicon with `uv` installed, after fetching and verifying the inputs, from the project root:

~~~sh
uv venv --python 3.12 build/water-env
uv pip install --python build/water-env/bin/python mlx==0.32.5 mlx-metal==0.32.5
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTRAIN_WATER=ON \
  -DMLX_DIR="$PWD/build/water-env/lib/python3.12/site-packages/mlx/share/cmake/MLX"
cmake --build build --target train_water
build/train_water
~~~

The C++ trainer computes scalar and vector distance features, invariant contractions and a neutral Coulomb descriptor. Separate models use Adam for 20 epochs. Every tenth record (zero-based) is reserved for validation before normalization, **not** an independent trajectory split. Checkpoints in `build/water-{2,3}b.safetensors` include normalization and fit metadata. The trainer compares a 64-case batch with double CPU evaluation. This experiment does not implement a complete MACE model, periodic electrostatics or validated forces. Disable the optional target with `cmake -S . -B build -DTRAIN_WATER=OFF` before removing the local MLX environment.

## Argon

W. Cencek, G. Garberoglio, A. H. Harvey, M. O. McLinden and K. Szalewicz, [supporting information](https://acs.figshare.com/articles/dataset/2386417), DOI 10.1021/jp4018579.s001, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) **noncommercial only**. Publisher archive MD5: `cb6e7c308a4d805a8e71b940b2b67abf`. Extract only the unchanged `E3.dat`. `reference::argon` preserves the two blocks in the order used by `Ar3.f`; `ArgonFit::energy` uses them to evaluate the nonadditive term in hartree from three distances in bohr. The C++ translation in `src/md/argon.cpp` is adapted from the supplement under the same CC BY-NC 4.0 terms, not the repository license. Six regression values come from gfortran-13 running `Ar3.f` with only the output format changed from `3g14.6` to `3es26.17`. This checks implementation agreement, not fit accuracy. The [Patkowski–Szalewicz pair paper](https://doi.org/10.1063/1.3478513) reports −99.291 ± 0.32 cm⁻¹ at 3.75 Å and a fitted well depth of 99.351 cm⁻¹ at 3.762 Å. These are checks, not enough to reconstruct the pair potential.

## Nuclear tables

[AMDC at IMP, 2026 files](https://amdc.impcas.ac.cn/masstables/Ame2026/filel.html): W. J. Huang et al., Chinese Physics C **50** 120002 and 120003 (2026); F. G. Kondev et al., [Chinese Physics C **50** 120001](https://doi.org/10.1088/1674-1137/aebced). No separate redistribution license verified for the ASCII files. Preserve citations and consult AMDC before redistribution.

`reference::nuclear` joins unrounded atomic masses to NUBASE ground states by (A,Z), retaining extra levels separately. Source units and extrapolation flags are explicit; the half-life field retains limits and its unit. The uranium check follows majority alpha or beta-minus branches at isotope resolution using ground-state records. `Nuclear::majorityPopulations` solves this idealized unit-branch chain with the Bateman equations (GMP/MPFR, 256 bits by default; elapsed seconds). Only distinct rates and measured half-lives with supported units are accepted. This is not a complete uranium model: feeding through Pa-234m, minor branches and measured charge radii are not included.
