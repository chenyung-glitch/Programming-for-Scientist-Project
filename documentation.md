# Scientific background and results

This page complements the project overview in [README.md](README.md). It
describes the assembly model, what the saved examples show, how to run them, and
which results are reproducible with the current code.

## Problem and graph model

Genome sequencing commonly produces many short reads rather than one complete
sequence. This project explores reconstructing a sequence from overlapping
reads. Reads are synthetic and error-free in the examples; this is a small
teaching model, not a production genome assembler.

For a read of length \(L\), the number of overlapping k-mers of length \(k\) is
\(\max(0, L-k+1)\). Each k-mer \(x\) becomes a directed edge
\(x[:-1] \rightarrow x[1:]\), joining its \((k-1)\)-base prefix and suffix.
Shared nodes represent overlaps between k-mers.

The complete-assembly goal is an Eulerian path: use every observed edge once.
For a directed path, one node has out-degree minus in-degree \(+1\) (the start),
one has \(-1\) (the end), and every other node is balanced. A balanced graph
can instead have an Eulerian cycle. To read a path as a sequence, take the
first node in full and append the last base of each following node.

The experiment compares the assembled sequence \(S\) with its known reference
\(G\) using Levenshtein edit distance \(d(G,S)\). The reported similarity is

\[
\text{accuracy} = 100\left(1 -
\frac{d(G,S)}{\max(|G|, |S|)}\right).
\]

This measures sequence similarity, not how many separate contigs or genomic
regions were recovered.

## Small worked example

The deterministic fixture has reference `ATGCGT`, reads `ATGC` and `GCGT`, and
\(k=3\). The reads produce `ATG`, `TGC`, `GCG`, and `CGT`, forming the path
`AT -> TG -> GC -> CG -> GT`. The current `python main.py --small_example`
run reconstructed `ATGCGT`, matching the reference.

The example figures were prepared with Copilot assistance. They are saved
examples; they were not regenerated as part of writing this page.

**Figure 1.** Nodes are \((k-1)\)-mers and labelled arrows are k-mers. The
highlighted endpoints are the Eulerian start and end.

![De Bruijn graph for the small example](figures/example_debruijn_graph.png)

**Figure 2.** The numbered arrows show the traversal order. Taking the first
node and appending one base per edge reconstructs the six-base sequence.

![Eulerian traversal for the small example](figures/example_eulerian_traversal.png)

**Figure 3.** The reads overlap on the reference, and their k-mers connect to
produce the same reconstruction.

![Read-to-sequence example](figures/example_sequence_reconstruction.png)

## Coverage and k-mer sweep

The saved sweep uses 500-base random genomes, 60-base reads, ten replicates,
seed 42, target coverage levels from 10% to 100%, and k values from 2 to 55.
Coverage is the proportion of distinct reference positions touched by at least
one read. A target \(c\) percent corresponds to a threshold of
\(\lceil |G|c/100\rceil\) covered positions; a final read can overshoot that
threshold.

The saved `results.json` contains 192 target-coverage/k combinations, each with
ten recorded accuracy values. Its recorded mean observed coverage ranges from
12.00% for the 10% target to 100.00% for the 100% target. The saved plots show
means with plus/minus one sample standard deviation. For example, the saved
results report 58.6% mean accuracy (9.1 percentage-point standard deviation)
for target 100% coverage at \(k=7\), while \(k=55\) reports 71.5% with a much
larger 33.8-point standard deviation. At target 10% and \(k=2\), the recorded
mean is 3.3%. These values illustrate that coverage and k-mer length both
affect the reconstruction, and that results can vary substantially between
replicates.

The figures and values in this section are archived project outputs, not a
claim that the current `--results` run completed successfully. In the current
working code, a deterministic check of the results sweep encountered
`RecursionError` at replicate 0, target coverage 90%, \(k=6\). The coverage
helper also currently calculates its reported fraction using the length of a
fixed-size coverage list, so it reports 100% regardless of how many positions
were covered. Therefore the archived coverage values do not match what the
current helper would report; the sweep should be rerun and the discrepancy
resolved before treating these plots as reproducible measurements.

**Figure 4.** Saved two-panel summary: mean accuracy versus k-mer length and
versus measured coverage, with error bars showing one sample standard
deviation.

![Saved coverage and k-mer accuracy results](figures/results_2d.png)

**Figure 5.** Saved three-dimensional view of mean accuracy across coverage
and k-mer length. The surface interpolates between the recorded experimental
points.

![Saved three-dimensional accuracy results](figures/results_3d.png)

## Running the examples

Run commands from the repository root after installing packages listed in
`requirements.txt`; environment setup is covered in
[CONTRIBUTING.md](CONTRIBUTING.md).

```bash
python main.py --small_example
python main.py --random_example
python main.py --results
python -m unittest test -v
```

`--small_example` runs the deterministic case above. `--random_example` runs a
seeded random example. `--results` runs the coverage/k sweep and asks the
plotting module to save the 2D and 3D figures. The current sweep may stop with
the recursion error described above, so successful completion is not
guaranteed.

## Limitations

- The reads are simulated, error-free substrings; sequencing errors and
  correction are not modeled.
- Repeats and ambiguous overlaps can produce multiple legal paths. A valid
  Eulerian path is not by itself proof that the assembly is the original
  genome.
- When a complete Eulerian path is unavailable, the implementation falls back
  to a bounded recursive DFS. Its call depth can exceed Python's recursion
  limit on larger graphs; the current sweep has demonstrated this failure.
- The experiment returns one sequence and scores it with edit distance. It
  does not report contig-level recovery, confidence intervals, or biological
  validation.
- The saved sweep needs to be regenerated after the current coverage-reporting
  and recursion issues are addressed.
