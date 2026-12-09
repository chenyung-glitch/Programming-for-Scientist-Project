from random import randint
from math import ceil

def generate_random_genome(g_length: int) -> str:
    """
    Description:
        - randomly generates genome string w size g_length
    
    Input:
        - g_length (int): length of genome
    
    Output:
        - genome (str): genome string
    """

    if g_length < 1:
        raise ValueError("g_length must be > 0.")

    genome_map = {1 : "A",2 : "T",3 : "C",4 : "G"}
    genome = ""

    for _ in range(g_length):
        genome += genome_map[randint(1,4)] # use randint to extend genome
    return genome


def generate_random_short_reads(genome: str, r_length: int, r_number: int, covered=None) -> list[str]:
    """
    Description:
        - randomly generates reads of the genome
    
    Input:
        - genome (str): genome string
        - r_length (int): length of the read
        - r_number (int): the number of reads
    
    Output:
        - read_list [str]: list of len r_number w reads of r_length
    """

    if not 1 <= r_length <= len(genome):
        raise ValueError("r_length must be > 1 and < len(genome)")
    if r_number < 0:
        raise ValueError("number of reads must be > 0")

    genome_upper_bound = len(genome) - r_length # cannot have r_length beyond genome index
    
    read_list = []
    for _ in range(r_number):
        read_position = randint(0,genome_upper_bound) # use randint to select random position in genome
        read_list.append(genome[read_position : read_position + r_length]) # append slice of r_length
    return read_list


def generate_kmers(read_list: list[str], k_length: int) -> list[str]:
    """
    Description:
        - generates all k-mers of length k_length from a list of reads

    Input:
        - read_list (list[str]): list of read strings
        - k_length (int): length of each k-mer

    Output:
        - kmer_list (list[str]): list of all generated k-mers
    """

    if k_length < 1:
        raise ValueError("kmer_length must be > 0.")

    kmer_list = []
    for read in read_list:
        for pos in range(len(read) - k_length + 1):
            kmer_list.append(read[pos : pos + k_length])

    return kmer_list


def generate_reads_for_coverage(genome: str, r_length: int, coverage: float) -> tuple[list[str], float]:
    """
    Description:
        - runs generate_random_short_reads until target coverage is reached
    
    Input:
        - genome (str): genome string
        - r_length (int): length of the read
        - coverage (float): percent coverage of genome
    
    Output:
        - read_list [str]: list of len r_number w reads of r_length
        - actual_coverage (float): percent coverage when threshold is reached
    """

    if not 1 <= r_length <= len(genome):
        raise ValueError("r_length must be > 1 and < len(genome)")
    if not 0 <= coverage <= 100:
        raise ValueError("coverage must be between 0 and 100")

    target = ceil(len(genome) * coverage / 100) # coverage calculation
    covered = set()
    read_list = []

    while len(covered) < target:
        read_list += generate_random_short_reads(genome, r_length, covered)

    actual_coverage = 100 * len(covered) / len(genome)

    return read_list, actual_coverage