# Water trimers — reference vs neural network

[Watch the comparison](trimer-energy-comparison.mp4)

Each view shows three water molecules. You could estimate their interaction energy by adding up the contributions from the three possible pairs. But the presence of a third molecule can change how the other two interact. The colour shows the extra contribution that the pair calculation misses. A negative value lowers the energy relative to that estimate; a positive value raises it.

The left panel shows the published energy and the right shows the neural network’s prediction for the same arrangement. The small white dots are hydrogen nuclei. The larger dots are oxygen nuclei, coloured blue for a negative contribution and orange for a positive one. Stronger colour means a larger magnitude on the same non-linear scale. The colour describes the whole group. Dot sizes are for visibility.

Watch the third view, starting at 6 seconds. The colours switch between blue and orange across the panels. The network gets the sign wrong here. Each camera turn covers 180°. Each cut brings up a different arrangement from the validation set. The molecules are not moving from one arrangement to the next.

## Reading the results

We ranked the examples by the size of the prediction error, ignoring its sign. The first example has a smaller error than about 90% of the set. The last is near the worst 1%. Energy is in millihartree (mHa), a thousandth of a hartree. One bohr is about 0.0529 nm.

| Start (s) | Absolute error percentile | Dataset row (0-based) | Width per side (bohr) | Reference (mHa) | Model (mHa) |
|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 12370 | 25.91 | -0.03615 | -0.05727 |
| 3 | 50 | 36920 | 15.44 | -0.70816 | -0.56843 |
| 6 | 90 | 19260 | 16.18 | -0.39296 | 0.09482 |
| 9 | 99 | 45170 | 15.36 | 1.95770 | 0.59343 |

We tested the saved MLX model in double precision on arrangements kept out of training. The root-mean-square error, which gives more weight to larger mistakes, was 0.39483 mHa across 4534 validation clusters (every tenth row). This tests the predicted energies. It does not tell us how accurately the model predicts forces or how molecules move in liquid water.

Source: [Zhu & Paesani, 2025](https://doi.org/10.1021/acs.jctc.5c00407), MB-pol(PIFS) training geometries, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
