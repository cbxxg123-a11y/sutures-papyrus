# Sutures · review a gap in a papyrus fibre

A nearby fibre may tell you how a missing segment bends. Choose two endpoints in a WEBKNOSSOS NML annotation. Sutures draws a **separate proposal tree** for inspection, and can put two simpler alternatives next to it. It reads the existing annotation, needs no model weights or GPU, and never joins your trees in place.

![A good transfer and a bad one, deliberately selected extremes](figures/extremes.png)

On the left, six neighbouring traces suggest a turn the two stubs almost miss. On the right, seven neighbours pull the candidate away from its reference. These are the largest gain and loss among 6,982 held-out long masks, measured against the better of a straight line and tuned endpoints for each mask. The panels use separate vertical scales and project along the average transverse correction. **Inspect the actual volume before accepting any connection.**

## Make a first proposal

Use Python 3.11 or later and a fresh environment. The commands below assume a shell in the project directory. The example downloads 8 public annotation files for noncommercial research. See [data credits](DATA.md) first. No raw NML files are included.

~~~sh
python -m pip install -r requirements.txt
python -m unittest test_gap
python fetch.py s3
python propose.py nml/fibers_s3_03494z_01494y_00494x_512_v00.nml bend --example 905 --gap 144 --controls
~~~

To repeat the difficult example on the right, fetch group s5 and use tree 986 from the following file.

~~~sh
python fetch.py s5
python propose.py nml/fibers_s5_15494z_04494y_02494x_512_v01.nml miss --example 986 --gap 144 --controls
~~~

The example mode hides a known span internally. The original annotation remains available for comparison. On a real break, select two **endpoint node IDs** from different unbranched trees in the same NML file. Use a new directory each time. For example, if the node IDs are 412 and 903, run the following command.

~~~sh
python propose.py regional.nml suggestion --nodes 412 903 --controls
~~~

- Open the separate **review.nml** in a compatible [NML viewer](https://docs.webknossos.org/webknossos/data/nml.html) over the matching existing dataset. Cyan is the joint proposal. With controls on, orange uses the stubs and grey is straight. Each labelled proposal uses new IDs. No edges to source trees are created. Use a duplicate working annotation for visual checks.
- **curves.csv** preserves the floating-point coordinates of 33 samples per method. The NML rounds to integer voxels and removes successive exact repeats.
- **context.json** lists the source checksum, two selected nodes, excluded trees, supporting fibre count, a weight sum and review alerts. These weights are geometric heuristics, not probabilities.
- Follow the path through orthogonal CT views. Check whether the fibre and its neighbours stay on the same sheet. Discard ambiguous proposals. Preview files may contain the local experiment name and geometry. Keep them with the source data.

The parser requires an explicit isotropic voxel scale and handles simple undirected paths. It follows the edge graph, collapses repeated coordinates and skips branched, disconnected and degenerate paths. Work on small regional inputs. All tuning here used 7.91 µm voxels. The tool has a 128 MiB file limit. Anisotropic data, other voxel sizes, large missing sheets, unknown endpoint pairing and crossings remain outside this evaluation.

## Held-out measurements

We developed all geometric rules on the eight s1a cubes. Before fetching s3 and s5 we saved [the split, criterion and implementation hashes](lock.json). The source files are checked against those hashes when the benchmark starts. This is a local record, with no public timestamping service. Each manual path supplies a central gap when long enough. The full target tree is excluded from the reference set, and only the two visible stubs reach the estimator. Each other eligible trace is available unless the half-density control removes it.

![Improvement in 21 of the 23 evaluation cubes](figures/regions.png)

| Nominal gap in voxels | Reference density | Gaps | Line | Hermite | Tuned ends | Neighbours only | Joint | Drop vs tuned ends |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **96** | **All other traces** | **7,570** | 5.294 | 4.883 | 4.723 | 4.449 | **4.245** | **10.1%** |
| 48 | All other traces | 7,568 | 2.599 | 2.335 | 2.243 | 2.435 | 2.174 | 3.1% |
| 144 | All other traces | 6,982 | 7.757 | 7.437 | 7.090 | 5.849 | 5.847 | 17.5% |
| 96 | About half | 7,570 | 5.294 | 4.883 | 4.723 | 4.840 | 4.421 | 6.4% |

Entries are mean 3D errors in voxels, lower is better. First average 31 interior probes along each curve, then paths in each cube, cubes in each scroll, then the two scrolls equally. Gaps are counts. The 96-voxel case is primary. Its error fell by 12.0% on s3 and 7.8% on s5. Both improved and the combined reduction cleared the prespecified 5% bar. Two small s5 cubes deteriorated by 2.5% and 2.6%. At length 144 the neighbours-only ablation is almost as good as the full method, and slightly better on s3.

In the primary condition, 4,953 individual gaps improved, 128 tied to the saved precision and 2,489 got worse. The number whose worst sampled distance exceeded 12 voxels fell from 1,637 to 1,123. These are sampled errors, not counts of sheet jumps. With no suitable support, the joint estimate reduces to the tuned endpoint rule. Every eligible gap is scored.

![Observed cases at three percentiles including a failure](figures/cases.png)

The three rows use the nearest ordered sample to the 90th, 50th and 10th percentiles of improvement over tuned ends. Some paths remain poorly reconstructed even when their mean errors improve. The axes in this figure use the principal transverse displacement of the hidden path for display only. The estimator never uses it.

A secondary check after inspecting the main results rounded coordinates to the viewer grid. With 63 interior probes, the error went from 4.666 to 4.197 voxels. A separate point-to-polyline calculation measuring distance both ways gave 4.319 to 3.871. See [the full protocol](METHOD.md), [all regional results](tables/cubes.csv), [the scroll means](tables/scrolls.csv) and [the secondary checks](tables/secondary.csv).

## Scope of the evidence

These are artificial gaps in real hand-traced fibres. Endpoints are given. Cubes share a scroll and different gap lengths reuse paths. There are only two held-out scrolls. No claim of statistical independence across gaps, improved CT tracing, better spiral fit, successful text recovery or reduced annotation time follows from this experiment. The proposed use is a review aid when support annotations already exist. A useful next trial would give annotators the same CT regions with and without the overlay and record correction time and layer crossings.

This is an independent research prototype. Codex generated the implementation, analysis, figures and documentation. No upstream integration, human annotation trial or official endorsement is implied. See [licensing and credit](DATA.md).
