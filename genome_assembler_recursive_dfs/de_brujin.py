from __future__ import annotations

class Node:
    def __init__(self, node_key: str) -> None:
        """
        Description:
            - node representing a (k-1)-mer

        Attributes:
            - node_key (str): node sequence
            - in_edges (list[Edge]): incoming edges
            - out_edges (list[Edge]): outgoing edges
        """

        self.node_key: str = node_key # nucleotide sequence represented by the node
        self.in_edges: list[Edge] = [] # adj list of edges entering node
        self.out_edges: list[Edge] = [] # adj list of edges exiting the node


class Edge:
    def __init__(self, kmer: str, source: Node, target: Node) -> None:
        """
        Description:
            - directed edge representing the k-mer (between (k-1)-mers)

        Attributes:
            - kmer (str): k-mer edge
            - source (Node): starting node key (nucleotide (k-1)-mer)
            - target (Node): destination node key
        """

        self.kmer: str = kmer # the kmer edge
        self.source: Node = source # source node key
        self.target: Node = target # target node key


class DeBruijnGraph:
    def __init__(self) -> None:
        """
        Description:
            - initializes an empty directed de Bruijn graph

        Attributes:
            - nodes (dict[str, Node]): maps (k-1)-mer str sequences to nodes
            - edges (list[Edge]): list of all unique edges
            - kmers (set[str]): set of all unique k-mers
            - k (int | None): fixed k-mer length
        """

        self.nodes: dict[str, Node] = {} # dict of all nodes mapping string key to Node object
        self.edges: list[Edge] = [] # k-mer list
        self.kmers: set[str] = set() # NOTE: prevents duplicate edges
        self.k: int | None = None 


    def add_kmer(self, kmer: str) -> None:
        """
        Description:
            - adds a unique k-mer to the graph as a directed edge

        Input:
            - kmer (str): single k-mer sequence

        Output:
            - None
            - Creates Node objects and Edge set given a k-mer
        """

        if len(kmer) < 2 or (self.k is not None and len(kmer) != self.k):
            raise ValueError("k-mer must have len ≥ 2")

        self.k = len(kmer) # assign after len check

        if kmer in self.kmers:
            return

        self.kmers.add(kmer) # add k-mers to set

        prefix, suffix = kmer[:-1], kmer[1:] # get prefix and suffix to define nodes
        for key in (prefix, suffix):
            if key not in self.nodes:
                self.nodes[key] = Node(key) # use prefix and suffixes to create node object

        source = self.nodes[prefix] # store node objects
        target = self.nodes[suffix]


        edge = Edge(kmer, source, target) # create edge + store
        source.out_edges.append(edge)
        target.in_edges.append(edge)
        self.edges.append(edge)


    def find_start_node(self) -> Node | None:
        """
        Description:
            - identifies a start node for Eulerian path (In-degree == 0)

        Input:
            - None

        Output:
            - start (Node): candidate starting node
            - None --> if node degrees are invalid or graph is empty
                *** Fall back on DFS traversal
        """

        starts: list[Node] = [] # potential start nodes
        ends: list[Node] = [] # potential end nodes

        for node in self.nodes.values():
            difference = len(node.out_edges) - len(node.in_edges) # d(v)= outdegree(v) - indegree(v)

            if difference == 1:
                starts.append(node) # > 0 is more out than in, so start node

            elif difference == -1: # < 0 is less out than in, so end node
                ends.append(node)

            elif difference != 0: # No start found
                return None

        if len(starts) == len(ends) == 1:
            return starts[0] # single start found! return start

        if starts or ends: # else ignore. NOTE: we cannot work with multiple starts for euler path!!!!
            return None

        # at this point, all nodes must have equal degree, indicating a cycle
        for node in self.nodes.values():
            if node.out_edges:
                return node # return an arbitrary node in the cycle
        return None


def eulerian_path(graph: DeBruijnGraph) -> list[Node] | None:
    """
    Description:
        - Hierholzer's algorithm to traverse every edge exactly once (every k-mer)
        - verifies that the traversal includes all graph edges

    Input:
        - DeBruijnGraph (graph obj): graph to traverse

    Output:
        - path (list[Node]): Eulerian path
        - None: no euler path possible
    """

    start = graph.find_start_node()

    if start is None: # exit traversal if no start
        return None

    unused: dict[Node, list[Edge]] = {node.out_edges.copy() for node in graph.nodes.values()}
    # map each node to its outgoing edge list (dict)
    # copy the outgoing edge list (contains all unused nodes)

    stack: list[Node] = [start] # begin stack data structure
    path: list[Node] = [] # output

    while stack:
        node = stack[-1]

        if unused[node]:
            stack.append(unused[node].pop().target)

        else:
            path.append(stack.pop()) # no edges remain, pop end node

    if len(path) != len(graph.edges) + 1: # ensure all edges visited else return None
        return None

    return path[::-1]


def dfs_longest_path(graph: DeBruijnGraph, max_steps: int = 2000) -> list[Node]:
    """
    Description:
        - recursive DFS to deepest node
        - runs on nodes with zero incoming edges to find longest residual assembly
        - step limit to prevent exponential time traversal

    Input:
        - DeBruijnGraph (graph obj): graph to traverse
        - max_steps (int): minimum exploration budget per start node

    Output:
        - best_path (list[Node]): longest residual assembly discovered
    """

    if max_steps < 1:
        raise ValueError("max_steps must be > 0")

    best_path = []
    budget = max(max_steps, 4 * len(graph.edges)) # NOTE: due to branching in graph, edges can be traversed by DFS multiple times
    # taking max allows traversal of edges multiple times
    # NOTE: A grid graph is possible, so DFS could potentially explore 4 times the edge set for a given start node through backtracking

    
    for start in graph.nodes.values(): # DFS begins only from nodes satisfying indegree(v)=0
        if start.in_edges:
            continue

        # initialize
        path = [start]
        used = set()
        steps = 0

        def dfs(node: Node) -> None:
            """
            Description:
                - recursively dfs exploring unused outgoing edges
                - updates the longest discovered path

            Input:
                - node (Node): current node in traversal

            Output:
                - None
            """

            if len(path) > len(best_path):
                best_path[:] = path

            for edge in node.out_edges:

                if (steps >= budget or len(best_path) == len(graph.edges) + 1):
                    return

                if edge not in used: # edge used yet
                    steps += 1 # increment counter
                    used.add(edge)
                    path.append(edge.target)

                    dfs(edge.target) # recurse on next node

                    path.pop()
                    used.remove(edge)

        dfs(start)

    return best_path


def path_to_sequence(path: list[Node]) -> str:
    """
    Description:
        - reconstructs path from overlapping nodes list

    Input:
        - path (list[Node]): ordered list of traversed nodes

    Output:
        - sequence (str): reconstructed nucleotide sequence
    """

    if not path:
        return ""
    
    sequence = path[0].node_key
    for node in path[1:]:
        sequence += node.node_key[-1] # add the last element of each overlap between nodes to reconstruct seq
    
    return sequence
