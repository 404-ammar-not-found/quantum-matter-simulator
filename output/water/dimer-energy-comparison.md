# Water dimers — reference vs neural network

[Watch the comparison](dimer-energy-comparison.mp4)

Each view shows two water molecules. How much does bringing them together change their energy? The zero of energy is what you would get if you moved the molecules far apart without changing the shape of either one. A negative value means the pair has a lower energy together. A positive value means it costs energy to put them in that arrangement.

The left panel shows the published energy and the right shows the neural network’s prediction for the same arrangement. The small white dots are hydrogen nuclei. The larger dots are oxygen nuclei, coloured blue for a negative contribution and orange for a positive one. Stronger colour means a larger magnitude on the same non-linear scale. The colour describes the whole group. Dot sizes are for visibility.

Watch the third view, starting at 6 seconds. The colours switch between blue and orange across the panels. The network gets the sign wrong here. Each camera turn covers 180°. Each cut brings up a different arrangement from the validation set. The molecules are not moving from one arrangement to the next.

## Reading the results

We ranked the examples by the size of the prediction error, ignoring its sign. The first example has a smaller error than about 90% of the set. The last is near the worst 1%. Energy is in millihartree (mHa), a thousandth of a hartree. One bohr is about 0.0529 nm.

| Start (s) | Absolute error percentile | Dataset row (0-based) | Width per side (bohr) | Reference (mHa) | Model (mHa) |
|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 39350 | 14.73 | 0.65366 | 0.58449 |
| 3 | 50 | 21740 | 10.30 | 2.71305 | 2.40322 |
| 6 | 90 | 70430 | 9.65 | 0.85772 | -0.48615 |
| 9 | 99 | 1480 | 9.01 | 38.17634 | 41.83389 |

We tested the saved MLX model in double precision on arrangements kept out of training. The root-mean-square error, which gives more weight to larger mistakes, was 1.03421 mHa across 7100 validation clusters (every tenth row). This tests the predicted energies. It does not tell us how accurately the model predicts forces or how molecules move in liquid water.

Source: [Zhu & Paesani, 2025](https://doi.org/10.1021/acs.jctc.5c00407), MB-pol(PIFS) training geometries, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
