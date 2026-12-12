"""
Greedy Genome Gobblers - milestone demonstration script.

This script connects the pieces that already existed in the repository:

    genome.generate_kmers_for_read_list()  ->  list of k-mers
    de_brujin.DeBruijnGraph.add_kmer()     ->  graph nodes and edges
    de_brujin.eulerian_path()              ->  ordered node path
    de_brujin.path_to_sequence()           ->  reconstructed DNA

It does NOT add a new assembly algorithm and it does NOT evaluate accuracy on
realistic read sets. The goal is to show that the existing implementation can
reconstruct a small synthetic genome whose answer we already know.

Usage:
    python main.py --small_example     # deterministic ATGCGT example (primary demo)
    python main.py --random_example    # optional seeded random example, same pipeline
    python main.py --results # final results assembly accuracy as a function of k-mer and coverage
"""

import random
import sys
from random import seed
from statistics import mean

from data.small_dataset import SMALL_EXAMPLE
from de_brujin import DeBruijnGraph, eulerian_path, dfs_longest_path, path_to_sequence
from genome import (
    generate_kmer,
    generate_kmers_for_read_list,
    generate_random_genome,
    generate_random_short_reads,
    generate_reads_for_coverage
)
from visualization import plot_results

FIGURE_DIRECTORY = "figures"

def edit_distance(original, assembled):
    """
    Description:
        - calculates Levenstein distance between assembled genome and simulated ground-truth
    
    Input:
        - original (str): genome string
        - assembled (str): assmebled genome string
    
    Output:
        - dp[-1] (int): number of edits
    NOTE: DP approach copied code for classical Levenstein distance calculation

    author: ethan lucsik
    """

    if assembled in original or original in assembled: # assembled is an exact substring
        return abs(len(original) - len(assembled))

    previous = list(range(len(assembled) + 1)) # indexed assembled

    for i, base in enumerate(original, 1):
        current = [i]
        for j, other in enumerate(assembled, 1):
            current.append(min(previous[j] + 1, # incur penalty for deletion
                               current[j - 1] + 1, # incur penalty for insertion
                               previous[j - 1] + (base != other))) # incur penalty for substitution or match
                                # base != other --> indicator function 1 if True, 0 if False
        previous = current # replace prev row in DP matrix

    return previous[-1]

def assemble(reads, k):
    """
    Build a De Bruijn graph from reads and return one reconstruction.

    input:
    reads (list[str]): short read strings
    k (int): k-mer length

    output:
    dict: graph, k-mers, Eulerian node path (None if there is no valid path)
          and the reconstructed sequence (None if reconstruction failed)
    """

    kmer_list = generate_kmers_for_read_list(reads, k)

    graph = DeBruijnGraph()
    for kmer in kmer_list:
        graph.add_kmer(kmer)
    path = eulerian_path(graph)
    if not path:
        path = dfs_longest_path(graph)
    # Never invent a sequence when the graph does not admit an Eulerian path.
    sequence = path_to_sequence(path) if path is not None else None
    return {
        "kmers": kmer_list,
        "graph": graph,
        "path": path,
        "sequence": sequence,
    }

def assembly_accuracy(genome, assembled):
    """
    Description:
        - calculates normalized edit-distance between the original and assembled genomes

    Input:
        - genome (str): original genome sequence
        - assembled (str): assembled genome sequence

    Output:
        - accuracy (float): assembly similarity percentage
    
    author: ethan lucisk
    """
    length = max(len(genome), len(assembled))
    if length == 0: # if both genome and assembly are zero, then identical
        return 100.0
    
    distance = edit_distance(genome, assembled)
    return 100 * (1 - distance / length) # normalized edit distance for percent accuracy

def report(reference_genome, reads, k, result):
    """
    Print one assembly attempt in a fixed, readable format.

    input:
    reference_genome (str): ground truth used by the dataset
    reads (list[str]): the reads that were assembled
    k (int): k-mer length
    result (dict): output of assemble()
    """

    graph = result["graph"]
    sequence = result["sequence"]

    print("Reference genome: {}".format(reference_genome))
    print("Reads: {}".format(reads))
    print("K-mer length: {}".format(k))
    print()

    print("Generated k-mers:")
    print(", ".join(result["kmers"]))
    print()

    print("Graph nodes: {}".format(len(graph.nodes)))
    print("Graph edges: {}".format(len(graph.edges)))
    print()

    if sequence is None:
        print("Reconstructed sequence: <none>")
        print("Reconstruction successful: False")
        print(
            "Reason: the graph does not admit a single Eulerian path over all "
            "edges, so no sequence was produced."
        )
        return False

    print("Reconstructed sequence: {}".format(sequence))
    successful = sequence == reference_genome
    print("Reconstruction successful: {}".format(successful))

    if not successful:
        print(
            "Note: the assembled sequence differs from the reference genome. "
            "A valid Eulerian path over the observed k-mers is not by itself "
            "proof of a correct biological assembly."
        )

    return successful


def run_small_example():
    """Run the deterministic ATGCGT example and return whether it matched."""

    dataset = SMALL_EXAMPLE
    k = dataset["k"]

    # Confirm the fixture's reads really produce the documented k-mers, so any
    # future edit to the data or to generate_kmer() fails loudly.
    expected_kmers = dataset["expected_kmers"]
    actual_kmers = generate_kmers_for_read_list(dataset["reads"], k)
    if actual_kmers != expected_kmers:
        print("Dataset error: k-mers {} do not match expected {}".format(
            actual_kmers, expected_kmers
        ))
        return False

    print("Greedy Genome Gobblers")
    print("Milestone: De Bruijn graph assembly of a known synthetic genome")
    print("Dataset: {}".format(dataset["name"]))
    print()

    result = assemble(dataset["reads"], k)
    return report(dataset["reference_genome"], dataset["reads"], k, result)


def run_random_example(seed=601, genome_length=40, read_length=8,
                       read_number=12, k=5):
    """
    Optional seeded random example.

    The seed makes the run reproducible: the same seed always produces the same
    genome, the same reads, and therefore the same graph. Random sampling of
    reads may leave parts of the genome uncovered, so a failed reconstruction
    here is expected behaviour, not a bug in the graph traversal.
    """

    random.seed(seed)

    reference_genome = generate_random_genome(genome_length)
    reads, _ = generate_random_short_reads(
        reference_genome, read_length, read_number
    )

    print("Greedy Genome Gobblers")
    print("Optional random example (seed = {})".format(seed))
    print("Genome length: {}  read length: {}  reads: {}  k: {}".format(
        genome_length, read_length, read_number, k
    ))
    print()

    result = assemble(reads, k)
    report(reference_genome, reads, k, result)

    # Show the k-mers of the first read so the overlap structure stays visible.
    print()
    print("Example k-mers of the first read: {}".format(
        generate_kmer(reads[0], k)
    ))
    return result

def run_experiment(genome_length, read_length, coverages, k_values, replicates):
    """
    Description:
        - simulates full genome assembly across different read coverages and k-mer lengths

    Input:
        - genome_length (int): simulated genome length
        - read_length (int): sequencing read length
        - coverages (list[float]): target coverage percentages
        - k_values (list[int]): tested k-mer lengths
        - replicates (int): number of experimental trials

    Output:
        - results (dict): percent accuracy values per coverage vs. k-mer combination
        - mean_coverage (dict): average observed coverage for each target input threshold
    
    
    author: ethan lucsik
    """

    if not 2 <= read_length <= genome_length:
        raise ValueError("2 <= read_length <= genome_length")
    
    if any(not 2 <= k <= read_length for k in k_values):
        raise ValueError("all k must be between 2 and read_length")
    
    if replicates < 2:
        raise ValueError("two replicates needed for standard deviation calculation")

    results = {(coverage, k):[] for coverage in coverages for k in k_values}
    observed = {coverage:[] for coverage in coverages}

    for _ in range(replicates):
        genome = generate_random_genome(genome_length)
        for coverage in coverages:
            reads, actual_coverage = generate_reads_for_coverage(genome, read_length, coverage)
            observed[coverage].append(actual_coverage)

            for k in k_values:
                assembled = assemble(reads, k)["sequence"]
                accuracy = assembly_accuracy(genome, assembled)
                results[(coverage, k)].append(accuracy)

    mean_coverages = {coverage: mean(values) for coverage, values in observed.items()} # calculate mean coverage for plot
    return results, mean_coverages


def main():
    # Run the full assembly simulation across varying coverage and k-mer lengths,
    # using a fixed random seed for reproducibility, and visualize the aggregated results.
    # input genome_length, read_length, coverages (list), k_values (list), replicates
    # Note: read length should not exceed genome length. Err message will be raised

    arguments = sys.argv[1:]

    if "--random_example" in arguments:
        run_random_example()

    if "--small_example" in arguments:
        run_small_example()

    if "--results" in arguments:
        seed(42)
        genome_length = 500
        read_length = 60
        coverages = [10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 98, 100]
        k_values = [2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 20, 25, 30, 40, 50, 55]
        replicates = 10
        results, mean_coverages = run_experiment(
        genome_length, read_length, coverages, k_values, replicates)
        plot_results(results, mean_coverages)



if __name__ == "__main__":
    main()
