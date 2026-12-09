# Chain pair simplification under the continuous Fréchet distance: experiments

Code, input curves and recorded results for the experiments (Chapter 7) of the M.Sc. thesis

> Galit Gozoltzani, *The Chain Pair Simplification Problem under the Continuous Fréchet Distance*,
> The Open University of Israel, Department of Mathematics and Computer Science, December 2026.
> Supervisor: Dr. Omrit Filtser.

| Item in Chapter 7 | Command |
| --- | --- |
| Tables 7.2, 7.3 and 7.4, and the statistics quoted in Section 7.3 | `python report.py` |
| Figures 7.1 to 7.6 | `python figures.py` |
| Table 7.5 and Figure 7.7 (the synthetic illustration of Section 7.4) | `python synthetic.py` |
| Running the four methods and comparing with the recorded output sizes | `python reproduce.py --quick` |
| Validation of the CPS-2F implementation on 76 small inputs | `python check_small.py` |

## Contents

```
report.py       tables and statistics, from the recorded results
figures.py      Figures 7.1 to 7.6, from the recorded results
synthetic.py    Table 7.5 and Figure 7.7: five synthetic pairs and their auxiliary points
reproduce.py    runs the four methods on the saved inputs and compares with the recorded results
check_small.py  compares CPS-2F with exhaustive search and with the basic algorithm on 76 inputs
                with 2 to 5 vertices per curve
src/
  preprocessing.py          CPS-2F: extended curves, cutoffs of the fidelity tests, active states
  solvers.py                CPS-2F: the dynamic program of Section 5.4, and output reconstruction
  cps_paper_algorithms.py   extended curves, ID, the configuration-graph search for CPS-3F, and
                            the basic algorithm of Chapter 5 for CPS-2F
  curve_algorithms.py       Fréchet distance primitives and IC
  common.py                 single-threaded process settings
data/
  thesis_hurricane_pairs.csv    the 2,222 hurricane pairs: basin, sizes, mean edge lengths, delta3,
                                membership in the timed subset, and the alias H1..H33 used in Figure 7.2
  thesis_hurricane_tracks.npz   the 895 tracks of these pairs, one array per track id (projected, km)
  thesis_hurricane_tracks.csv   one row per track: storm name, season, basin, vertices, length, packedness
  curves.npz, pairs.csv         the inputs of the timed measurements: the 14 protein pairs and the
                                133 hurricane pairs of the timed subset (arrays <pair>__A and <pair>__B)
results/
  thesis_hurricanes.csv               all 2,222 hurricane pairs: one row per (pair, alpha, method)
  thesis_hurricanes_outputs.jsonl.gz  the complete records of that run, including the returned indices
  run1.csv, run2.csv, run3.csv        the timed measurements (protein pairs and timed subset)
  protein_coupling.csv                protein pairs at alpha = 0.5: output size and achieved coupling of
                                      IC and CPS-2F (drawn in Figure 7.2)
```

`src/` is the implementation used for the recorded runs, without code that the experiments do not
call.

## Requirements

Python 3.11 or later, NumPy, Numba, and Matplotlib for the figures:

```
pip install -r requirements.txt
```

The recorded results were obtained with Python 3.14, NumPy 2.5.3 and Numba 0.67.0, and the figures
were drawn with Matplotlib 3.11.

## Usage

### Tables and statistics

```
python report.py
```

reads the recorded results (no solver is run; a few seconds) and prints Tables 7.2, 7.3 and 7.4
and the numbers quoted in the text of Section 7.3: the coupling achieved by the independent
simplifications, the increase of the output size under coupling, the comparison of continuous and
discrete fidelity for each alpha, the size of the extended curves and of the set of valid
configurations relative to their worst-case bounds, the packedness estimates, and the running times.

### Figures

```
python figures.py
python synthetic.py
```

`figures.py` draws Figures 7.1 to 7.6 from the recorded results. `synthetic.py` generates the five
synthetic pairs of Section 7.4 (fixed seed), runs the auxiliary-point construction on them, prints
Table 7.5 and draws Figure 7.7. Both write PDF files to `figures/`.

### Running the methods

```
python reproduce.py --quick
```

runs IC, ID, CPS-2F and CPS-3F on six small pairs at alpha = 0.5 (under a minute, most of it Numba
compilation) and prints, for each run, the output sizes kA, kB and k, the recorded sizes, and
whether the output passed validation. Other options:

```
python reproduce.py --pairs AL031854__AL011991 EP111954__EP021984 --alpha 0.5
python reproduce.py --group protein --alpha 0.25 0.5 1 2
python reproduce.py --group timed_subset --alpha 0.5
python reproduce.py --group hurricanes --sample 40 --alpha 0.5
python reproduce.py --group hurricanes             # all pairs and all four alphas; takes days
```

`reproduce.py` writes its results to `reproduced.csv` and exits with a non-zero status if an output
fails validation or its sizes (kA, kB) differ from the recorded ones. It runs in a single process
without time or memory limits; the recorded runs executed each run in a separate process, with the
limits given under Recorded results.

### Validation on small inputs

```
python check_small.py
```

compares the output size k of CPS-2F with the optimum found by exhaustive search, and with the
output of the basic algorithm of Chapter 5 (`solve_cps(kind='CPS-2F')`), on 76 inputs with 2 to 5
vertices per curve. On 39 of these inputs no solution exists, and all three report this.

## Inputs and thresholds

* **Proteins** (14 pairs): the protein pairs of previous experimental work on chain pair
  simplification. Each chain is the sequence of observed C-alpha atoms (3D, in angstrom), subsampled
  by keeping every 16th vertex and the last one (15 to 31 vertices), after rigid structural
  alignment of the two chains.
* **Hurricanes** (2,222 pairs, 895 tracks): tracks from NOAA's HURDAT2 best-track archive (the
  releases of July 2016 for the Atlantic, seasons 1851 to 2015, and of May 2016 for the Pacific,
  seasons 1949 to 2015), in a planar projection in kilometres, with 25 to 98 vertices. The pairs
  are all pairs of tracks from the same basin that pass a similarity screen: the two start points,
  and the two end points, are within 500 km of each other, and the ratio of the track lengths is
  between 0.7 and 1.43.
* **Timed subset** (133 of the hurricane pairs): the pairs on which running times are measured,
  as defined in Section 7.2 of the thesis.

For a pair (A, B) and a multiplier alpha in {0.25, 0.5, 1, 2}: delta1 = alpha * (mean edge length
of A), delta2 = alpha * (mean edge length of B), and delta3 = d_dF(A, B), the discrete Fréchet
distance between the two inputs. The mean edge lengths and delta3 are stored at full precision in
`data/thesis_hurricane_pairs.csv` and `data/pairs.csv`.

## Methods

| Method | Fidelity (each curve to its simplification) | Coupling (between the simplifications) |
| --- | --- | --- |
| IC | continuous Fréchet, each curve independently | none |
| ID | discrete Fréchet, each curve independently | none |
| CPS-2F | continuous Fréchet | discrete Fréchet at most delta3 |
| CPS-3F | discrete Fréchet | discrete Fréchet at most delta3 |

All methods return vertex-restricted simplifications that keep the first and last vertex, and
minimize k = max(kA, kB). If the independent simplifications (IC for CPS-2F, ID for CPS-3F) already
satisfy the coupling constraint, they are optimal for the joint problem, so the search could stop
early. This early exit is not used in the experiments: the CPS-2F implementation does not include
it, and in the CPS-3F implementation it is disabled (`certificate=False`), so that both CPS methods
run the configuration-graph search.

## Validation of outputs

Every output, in the recorded runs and in `reproduce.py`, is checked independently of the solvers:
indices are increasing and keep both endpoints; the fidelity of each simplification is checked with
the continuous Fréchet decision procedure (IC, CPS-2F) or the discrete Fréchet distance (ID,
CPS-3F); for the CPS methods, the discrete Fréchet distance between the two simplifications is at
most delta3.

## Recorded results

Each row of `results/run*.csv` and of `results/thesis_hurricanes.csv` is one (pair, alpha, method).
Main columns:

* `m`, `n`: input sizes; `delta1`, `delta2`, `delta3`: thresholds
* `status`: `complete`, or `incomplete` with the reason in `failure_statuses`
* `kA`, `kB`, `k`: output sizes, k = max(kA, kB)
* `seconds`: running time, preprocessing included and validation excluded (in `run*.csv`, the median
  of three executions)
* `IC_output_dDF`: for IC, the discrete Fréchet distance between the two outputs (compare with
  `delta3` to see whether independent simplification violates the coupling)
* `m_star`, `n_star`: sizes of the extended curves (CPS-2F); `valid_active_configurations`: the
  number of configurations that the dynamic program evaluates

`results/thesis_hurricanes_outputs.jsonl.gz` holds one JSON record per row of
`thesis_hurricanes.csv`, with the returned indices, the result of every validation check, the
discrete Fréchet distance between the two outputs for every method, and the protocol of the run.

**Timed measurements** (`run1.csv`: 12 protein pairs and 33 hurricane pairs; `run2.csv`: 2 protein
pairs; `run3.csv`: 100 hurricane pairs). Each configuration was executed three times, with a time
limit of 600 seconds and a memory limit of 4 GB (`run1.csv`) or 12 GB (`run2.csv`, `run3.csv`) per
execution. Of the 2,352 configurations, one did not complete: CPS-2F at alpha = 2 on the protein
pair `1o7j.a__3jq0.a` exceeded the time limit in all three executions. CPS-2F at alpha = 2 on
`AL072006__AL011900` exceeded the 4 GB limit; it was repeated with a 12 GB limit and completed, and
the completed row is in `run2.csv`.

**All hurricane pairs** (`thesis_hurricanes.csv`). Each of the 35,552 configurations (2,222 pairs,
4 values of alpha, 4 methods) was executed once, with a time limit of 600 seconds and a memory
limit of 12 GB. All of them completed and passed validation. On the 133 pairs of the timed subset,
the output sizes kA and kB are equal to those of the timed measurements for every alpha and method.

All runs used one thread, on a laptop with an Intel Core i7-8550U and 16 GB of RAM, under
Windows 11.

**Packedness.** The `packedness` column of `data/thesis_hurricane_tracks.csv` holds the estimates
plotted in Figure 7.6, measured with centres at the vertices of the track and candidate radii at
the distances to the vertices, at the closest approach of each edge, and on a geometric grid.
`report.py` estimates the packedness of the protein chains with radii at the distances to the
vertices and on a geometric grid of 240 radii; on the 895 tracks this estimate differs from the
stored one by at most 0.002.

## License and citation

The software is released under the [MIT License](LICENSE). The hurricane tracks derive from NOAA's
HURDAT2 archive and the protein chains from the Protein Data Bank; these sources retain their own
terms. To cite this work, see [CITATION.cff](CITATION.cff).
