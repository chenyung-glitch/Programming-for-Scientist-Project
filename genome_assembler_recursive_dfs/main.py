from random import seed
from statistics import mean

from genome import (generate_random_genome, 
                    generate_reads_for_coverage, 
                    generate_kmers)

from de_brujin import (DeBruijnGraph, 
                       eulerian_path, 
                       dfs_longest_path,
                       path_to_sequence)

from visualization import plot_results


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


def assembly_accuracy(genome, assembled):
    """
    Description:
        - calculates normalized edit-distance between the original and assembled genomes

    Input:
        - genome (str): original genome sequence
        - assembled (str): assembled genome sequence

    Output:
        - accuracy (float): assembly similarity percentage
    """
    length = max(len(genome), len(assembled))
    if length == 0: # if both genome and assembly are zero, then identical
        return 100.0
    
    distance = edit_distance(genome, assembled)
    return 100 * (1 - distance / length) # normalized edit distance for percent accuracy


def build_graph(reads, k):
    """
    Description:
        - generates k-mers from reads, construct de Bruijn graph

    Input:
        - reads (list[str]): list of sequencing reads
        - k (int): k-mer length

    Output:
        - graph (DeBruijnGraph): constructed graph
    """

    graph = DeBruijnGraph()
    for kmer in generate_kmers(reads, k):
        graph.add_kmer(kmer)
    return graph


def assemble(reads, k):
    """Use a complete Eulerian path, or DFS for a partial assembly."""
    """
    Description:
        - construct de Bruijn graph from reads
        - run Eulerian traversal
        - fall back on DFS of partial assemblies

    Input:
        - reads (list[str]): list of sequencing reads
        - k (int): k-mer length

    Output:
        - sequence (str): reconstructed genome sequence
    """
    graph = build_graph(reads, k)
    path = eulerian_path(graph)

    if not path: # returns None if no single start, fall back DFS
        path = dfs_longest_path(graph)

    return path_to_sequence(path)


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
                assembled = assemble(reads, k)
                accuracy = assembly_accuracy(genome, assembled)
                results[(coverage, k)].append(accuracy)

    mean_coverages = {coverage: mean(values) for coverage, values in observed.items()} # calculate mean coverage for plot
    return results, mean_coverages


def main():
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
