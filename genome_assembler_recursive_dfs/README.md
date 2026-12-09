# Greedy Genome Gobblers — Eulerian + DFS assembly

Run `python main.py` with Matplotlib installed. It produces `assembly_accuracy_3d.png` and `assembly_accuracy_2d.png`.

## Modules
- `genome.py`: random genomes, error-free reads, measured base coverage, k-mers.
- `de_brujin.py`: directed graph, unique k-mer edges, complete Eulerian traversal, bounded recursive DFS partial assembly.
- `main.py`: experimental settings, graph construction, Eulerian-first assembly with DFS fallback, normalized Levenshtein similarity, replicate aggregation.
- `visualization.py`: mean accuracy surface and two error-bar plots (sample SD).

## Experiment
500 bp genomes, 60 bp reads, 12 target coverage levels, 16 k values (2 to 55), 10 replicates, seed 42. A new genome is generated per replicate and the same reads are used for all k at each coverage. Coverage is measured as unique base positions covered; target coverage can be exceeded by the final read. Figures use mean actual coverage.

## Traversals
Complete Eulerian paths use Hierholzer's algorithm with directed degree validation and an all-edges check. The Eulerian start has out-degree minus in-degree equal to one, or any nonempty node for a balanced cycle. DFS starts at every node with zero in-degree, without identifying connected components. A graph with no sources returns no DFS path; a valid complete Eulerian path or cycle can still be selected. It tracks edges on the current trail (not visited nodes), backtracks recursively, and records the longest candidate. The per-start edge-expansion budget defaults to max(2000, 4 * total graph edge count), so this is a bounded heuristic, not an exact longest-trail solver. Recursion is appropriate for the current 500 bp genomes; much larger genomes may exceed Python's recursion limit. The starting-node restriction can also miss trails starting inside a component with sources.

DFS is only called when complete Eulerian traversal fails, because a complete Eulerian traversal already uses every edge and cannot be beaten in length. Neither traversal mutates the graph. The reference genome is not used to choose the assembly. A shorter assembly is scored normally using normalized edit distance, and an empty assembly scores zero for a nonempty genome. The score measures similarity of one sequence, not total recovery across disconnected contigs. A longer candidate is not guaranteed to have a better edit-distance score.

Unique k-mer edges intentionally retain the length ceiling of 4**k + k - 1 bases (and often fewer). Branching, repeat collapse and insufficient overlaps remain limitations. No extra third-party libraries beyond Matplotlib are imported directly.
