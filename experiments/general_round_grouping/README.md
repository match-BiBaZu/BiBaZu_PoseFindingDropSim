# Geometry-derived rounded grouping validation

The default classifier derives its rounded features from geometry. No workpiece name or checksum selects its policy. Checksums are used for provenance and cache invalidation. Historical named algorithms are available only through explicit legacy model selection.

**246 simulator tests passed.** A final annotation-only refinement also passed 29 focused tests. The classification-only audit covers 42 geometries and 911 saved source anchors across 43 observation sets. Eleven geometries take the rounded branch; all 31 non-round controls retain byte-identical canonical full grouping JSON. Every rounded source anchor resolves back to its assigned family. Connector retains two families with 44 and 42 settled drops.

These comparisons reuse historical source catalogues and verified supplemental observations. They are not new drop experiments or a replacement for the current paper/plotter datasets. Original source orientations, raw records and geometry are unchanged.

## Rounded observation sets

| Workpiece | Observation set | Source anchors | Previous groups | Generalized groups |
| --- | --- | ---: | ---: | ---: |
| Kf1i | primary | 0 | 0 | 0 |
| Kf2a | primary | 3 | 3 | 3 |
| Kf4i | primary | 26 | 2 | 16 |
| Kk1a | primary | 3 | 3 | 3 |
| Kk2i | primary | 31 | 6 | 31 |
| Kk4a | primary | 121 | 3 | 3 |
| Kl1i | primary | 2 | 2 | 2 |
| Kl2a | primary | 27 | 7 | 27 |
| Kl4i | primary | 41 | 4 | 41 |
| Rl1a | primary | 30 | 23 | 17 |
| Connector | primary | 51 | 2 | 2 |
| Kf1i | verified_10000_moving_anchors | 2 | 2 | 2 |

The conservative large-feature rule preserves significant off-centre internal removals through a geometric mass-offset feature. Kf4i, Kk2i, Kl2a and Kl4i therefore retain more orientation distinctions than some older support/energy policies. This difference is reported rather than tuned away with part-specific settings. Rl1a is detected as rounded from its geometry despite its name. The empty historical Kf1i source catalogue is supplemented by two verified moving anchors.

## Shared policy and safeguards

- Detail scale: 1% of projected cross-section diameter; candidate axes are derived from geometry.
- Families: maximum 10-degree pairwise axis/feature spread and 5-degree support-normal tolerance.
- End reversal: proper-rotation agreement with coarse geometry, mass placement, inertia and original surfaces.
- Contact equivalence: broad flat supports and significant internal asymmetry remain explicit.
- Unmodelled curvature, such as an oval shaft, falls back to the general method instead of being declared clocking-equivalent.
- Accepted rounded profiles have at least 99% boundary coverage by the fitted circle and substantial flats.
- Complete-link grouping prevents chained over-merging; oblique poses use the same geometric metric.
- Assessment traces and source grouping use the same geometry matcher, including unseen clock angles.
- Ambiguous approximate queries remain explicit; exact macro-feature matches preserve known families.
- Manifests and summaries record the actual selected grouping model. Old physical allocations use their recorded model.

The source implementation is in [round_geometry.py](../../src/dashas_drop_sim/round_geometry.py) and [rounded_grouping.py](../../src/dashas_drop_sim/rounded_grouping.py). [Full comparison](saved_pose_comparison.csv) · [Verification](verification.json).
