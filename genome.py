from random import randint
from math import ceil

def generate_random_genome(g_length = int) -> str:
    """
    takes as input an integer length and returns a randomly generated genome string with size of g_length
    
    input:
    g_length (int): length of genome
    
    output:
    str: genome string with length of g_length

    author: timothy lai
    """

    if g_length < 1:
        raise ValueError("g_length must be > 0.")

    genome_map = {1 : "A",2 : "T",3 : "C",4 : "G"}
    genome = ""
    for _ in range(g_length):
        genome += genome_map[randint(1,4)]
    return genome

def generate_random_short_reads(genome = str, r_length = int, r_number = int) -> tuple[list[str], int]:
    """
    takes as input a string and two ints as the genome string, length of the read, and number of reads and returns
    a list of size r_number with reads of size r_length
    
    input:
    genome (str): genome string
    r_length (int): length of the read
    r_number (int): the number of reads
    
    output:
    list[str]: list of size r_number with reads with length r_length
    int: the position of the read in the genome
    
    author: timothy lai, ethan lucsik
    """

    if not 1 <= r_length <= len(genome):
        raise ValueError("r_length must be > 1 and < len(genome)")
    if r_number < 0:
        raise ValueError("number of reads must be > 0")

    genome_upper_bound = len(genome) - r_length
    read_list = []
    for _ in range(r_number):
        read_position = randint(0,genome_upper_bound)
        read_list.append(genome[read_position : read_position + r_length])
    return read_list, read_position

def generate_kmers_for_read_list(read_list = list[str], k_length = int) -> list[str]:
    """
    takes as input a list of strings read_list and an int k_length and returns a list of all substrings for each read
    in read_list with k-mer length of k_length
    
    input:
    read_list (list[str]): list of read string
    k_length (int): length of the k-mer
    
    output:
    list[str]: list of all substrings for each read in read_list with k-mers of length k_length

    author: timothy lai
    """

    kmer_list = []
    for read in read_list:
        kmer_list += generate_kmer(read, k_length)
    return kmer_list
    
def generate_kmer(read = str, k_length = int) -> list[str]:
    """
    takes as input a string read and an int k_length and returns a list of all substrings of read with k-mer length of k_length
    
    input:
    read (str): read string
    k_length (int): length of the k-mer
    
    output:
    list[str]: list of all substrings of string read with k-mers of length k_length

    author: timothy lai
    """

    kmer_list = []
    for pos in range(0, len(read) - k_length + 1):
        kmer_list.append(read[pos : pos + k_length])
    return kmer_list


def generate_kmers(read_list: list[str], k_length: int) -> list[str]:
    """
    Description:
        - generates all k-mers of length k_length from a list of reads

    Input:
        - read_list (list[str]): list of read strings
        - k_length (int): length of each k-mer

    Output:
        - kmer_list (list[str]): list of all generated k-mers

    author: ethan lucsik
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
    
    author: ethan lucsik
    """

    if not 1 <= r_length <= len(genome):
        raise ValueError("r_length must be > 1 and < len(genome)")
    if not 0 <= coverage <= 100:
        raise ValueError("coverage must be between 0 and 100")

    target = ceil(len(genome) * coverage / 100) # coverage calculation
    covered = [0] * len(genome)
    read_list = []
    while sum(covered) < target:
        read, position = generate_random_short_reads(genome, r_length, 1) # make one random read
        read_list += read # add reads to read list
        covered[position : position + r_length] = [1] * (r_length) # list of covered sites that are 1 when covered by read and 0 when not

    actual_coverage = 100 * len(covered) / len(genome)

    return read_list, actual_coverage