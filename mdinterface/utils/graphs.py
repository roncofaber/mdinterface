#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Graph-based utilities for molecular topology analysis.

Builds NetworkX bond graphs from ASE Atoms objects and provides helpers for
finding neighbours, equivalent atoms, improper dihedral centres, atom types,
and shortest-path distances used during topology construction.
"""

# repo
from .auxiliary import as_list
from .logger import warn_user

# not repo
import collections
import numpy as np
from ase import neighborlist
from ase.data import chemical_symbols, covalent_radii
from collections import defaultdict

# networking
import networkx as nx
# from networkx.algorithms.isomorphism import GraphMatcher

#%%
# bunch of functions to work with NetworkX graphs

def get_nth_neighbors(graph, start_node, n):
    visited = set()
    queue = collections.deque([(start_node, 0)])
    neighbors = []

    while queue:
        current_node, depth = queue.popleft()
        if depth > n:
            break
        if current_node not in visited:
            visited.add(current_node)
            if depth > 0:  # Exclude the start_node itself
                neighbors.append(current_node)
            for neighbor in graph.neighbors(current_node):
                if neighbor not in visited:
                    queue.append((neighbor, depth + 1))

    return neighbors

BOND_TOLERANCE = 0.4  # Å beyond the covalent radii, as in CSD connectivity
_DOUBTFUL_MARGIN = 0.1
_MAX_NEIGHBORS = {"H": 1, "B": 4, "C": 4, "N": 4, "O": 3, "F": 1}
_NONMETALS = set("H He B C N O F Ne Si P S Cl Ar Ge As Se Br Kr Sb Te I Xe At Rn".split())
METALS = frozenset(chemical_symbols[1:]) - _NONMETALS


def molecule_to_graph(molecule, cutoff_scale=1.0, unbonded=METALS, bonded_pairs=(), warn=False):
    """
    Bond graph of a structure from interatomic distances.

    Atoms are bonded when closer than the sum of their covalent radii, times
    *cutoff_scale*, plus ``BOND_TOLERANCE``.

    Parameters
    ----------
    molecule : ase.Atoms
        Structure to analyse, with its periodic boundary conditions.
    cutoff_scale : float, default 1.0
        Scale factor of the covalent radii.
    unbonded : collection of str
        Elements that form no bonds. Defaults to all metals.
    bonded_pairs : collection of frozenset of str
        Element pairs that bond even if *unbonded* names one of them.
    warn : bool, default False
        Emit a ``UserWarning`` for distances close to the limit and atoms
        with more neighbours than their element allows.

    Returns
    -------
    networkx.Graph
        Nodes are atom indices with an ``element`` attribute.
    """
    symbols = molecule.get_chemical_symbols()
    graph = nx.Graph()
    graph.add_nodes_from((index, {"element": symbol}) for index, symbol in enumerate(symbols))

    radii = cutoff_scale * covalent_radii[molecule.numbers]
    first, second, distances = neighborlist.neighbor_list(
        "ijd", molecule, radii + (BOND_TOLERANCE + _DOUBTFUL_MARGIN) / 2)
    excess = distances - radii[first] - radii[second] - BOND_TOLERANCE
    linked = "is_connected" in molecule.arrays

    doubtful = {}
    for i, j, distance, extra in sorted(zip(first.tolist(), second.tolist(), distances.tolist(), excess.tolist())):
        pair = frozenset((symbols[i], symbols[j]))
        if not pair.isdisjoint(unbonded) and pair not in bonded_pairs:
            continue
        if linked and molecule.arrays["mon_id"][i] != molecule.arrays["mon_id"][j] \
                and not (molecule.arrays["is_connected"][i] and molecule.arrays["is_connected"][j]):
            continue
        if extra < 0:
            graph.add_edge(i, j)
        if i < j and abs(extra) < _DOUBTFUL_MARGIN:
            doubtful[f"{symbols[i]}{i}-{symbols[j]}{j}"] = (distance, "bonded" if extra < 0 else "not bonded")

    if warn:
        _warn_doubtful_bonds(graph, doubtful)
    return graph


def _warn_doubtful_bonds(graph, doubtful):
    notes = [f"{name} at {distance:.2f} Å counts as {status}" for name, (distance, status) in doubtful.items()]
    for node, element in graph.nodes(data="element"):
        neighbors = len(set(graph[node]) - {node})
        if neighbors > _MAX_NEIGHBORS.get(element, neighbors):
            notes.append(f"{element}{node} has {neighbors} bonds")
    if notes:
        more = f" and {len(notes) - 3} more" if len(notes) > 3 else ""
        warn_user(f"Doubtful bonds detected from distances: {'; '.join(notes[:3])}{more}. Check the geometry, or set "
                  "the bonds with connectivity or smiles.")

def find_atom_types(graph, max_depth=1):
    
    # Get chemical symbols
    symbols = [data["element"] for node, data in graph.nodes(data=True)]
    
    # Create a dictionary to store the unique atom types and their IDs
    atom_types = {}
    type_id = 0

    # Create an array to store the type ID of each atom
    atom_type_ids = np.zeros(graph.order(), dtype=int)

    # Iterate over each node in the graph
    for node in graph.nodes:
        # Get the element of the current atom
        element = symbols[node]
        
        # Get the elements of the nth nearest neighboring atoms
        nth_neighbors = get_nth_neighbors(graph, node, max_depth)
        neighbor_elements = sorted([symbols[neighbor] for neighbor in nth_neighbors])
        
        # Create a unique identifier for the atom type
        atom_type = (element, tuple(neighbor_elements))
        
        # Assign an ID to the atom type if it is not already in the dictionary
        if atom_type not in atom_types:
            atom_types[atom_type] = type_id
            type_id += 1
        
        # Store the type ID in the array
        atom_type_ids[node] = atom_types[atom_type]

    return atom_type_ids, {v: k for k, v in atom_types.items()}

# Similar to find_atom_types but classifies atoms by their full graph neighbourhood
def find_equivalent_atoms(graph):

    def get_distance_groups(graph, start_node):
        # Get the shortest path lengths from the source node to all other nodes
        path_lengths = nx.single_source_shortest_path_length(graph, start_node)
    
        # Group nodes by their distances
        max_distance = max(path_lengths.values())
        distance_groups = [[] for _ in range(max_distance + 1)]
    
        for node, distance in path_lengths.items():
            distance_groups[distance].append(graph.nodes[node]["element"])
    
        # Sort each group alphabetically
        for group in distance_groups:
            group.sort()
    
        return distance_groups
    
    # Dictionary to store distance groups for each start node
    all_distance_groups = {}
    
    # Iterate over all nodes in the graph
    for start_node in graph.nodes():
        distance_groups = get_distance_groups(graph, start_node)
        all_distance_groups[start_node] = distance_groups
    
    # Dictionary to store nodes by their distance group representation
    distance_group_to_nodes = defaultdict(list)
    
    for node, distance_groups in all_distance_groups.items():
        # Convert distance groups to a tuple of tuples for hashable comparisons
        distance_groups_tuple = tuple(tuple(group) for group in distance_groups)
        distance_group_to_nodes[distance_groups_tuple].append(node)
    
    # Sort the distance groups alphabetically
    sorted_distance_groups = sorted(distance_group_to_nodes.items(), key=lambda x: x[0])
    
    # Assign labels to nodes
    node_labels = [[] for _ in range(graph.order())]
    label = 0
    for distance_groups_tuple, nodes in sorted_distance_groups:
        for node in nodes:
            node_labels[node] = label
        label += 1
    node_labels = np.array(node_labels)
    
    
    node_list = {}
    
    for cc, lab in enumerate(node_labels):
        idxs = np.atleast_1d(np.squeeze(np.argwhere(node_labels == lab)))
        node_list[cc] = idxs
        
    return node_list, node_labels


def find_unique_paths_of_length(graph, length):
    def dfs(current_node, current_path):
        if len(current_path) == length + 1:
            # Check if the reverse of the path already exists
            if tuple(current_path[::-1]) not in paths:
                paths.add(tuple(current_path))
            return
        for neighbor in graph.neighbors(current_node):
            if neighbor not in current_path:  # Avoid cycles
                dfs(neighbor, current_path + [neighbor])

    paths = set()
    for node in graph.nodes:
        dfs(node, [node])
    
    # Convert set of tuples back to list of lists
    paths = [list(path) for path in paths]
    
    # Sort paths lexicographically
    paths.sort()
    
    return np.array(paths, dtype=int)

def find_improper_idxs(graph):
    nodes = [node for node, degree in dict(graph.degree()).items() if degree == 3]

    # Find all nodes connected to those nodes
    improper_idxs = []
    for node in nodes:
        improper_idxs.append(sorted([node,* graph.neighbors(node)]))
        
    return improper_idxs

def find_relevant_distances(graph, Nmax, Nmin=0, centers=None, Ninv=0):
    
    # get list of relevant nodes
    if centers is None:
        relevant_nodes = graph.nodes()
    else:
        relevant_nodes = as_list(centers)
    
    # Set to store unique pairs
    unique_pairs = set()

    # Iterate over all nodes in the graph
    for node1 in relevant_nodes:
        # Get the shortest path lengths from node node to all other reachable nodes
        shortest_paths = nx.single_source_shortest_path_length(graph, node1)
        
        longest_path = max([dist for _, dist in shortest_paths.items()])
        
        # Collect pairs where the distance is within N but above Nmin
        for node2, distance in shortest_paths.items():
            if distance <= Nmax and distance > Nmin:
                # Use tuple (min(node, n), max(node, n)) to avoid duplicates
                pair = (min(node1, node2), max(node1, node2))
                unique_pairs.add(pair)
            elif Ninv > longest_path - distance:
                pair = (min(node1, node2), max(node1, node2))
                unique_pairs.add(pair)

    # Convert set to list
    unique_pairs_list = list(unique_pairs)
    unique_pairs_list.sort()
    
    return np.array(unique_pairs_list, dtype=int)
