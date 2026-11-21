# single_row_brute_force.py
import itertools
from typing import Callable
from networkx import DiGraph
import networkx as nx
import sys

from ..core import (ArcSTSP, DrppRow, SteinerRow, walk_distance,
    calc_stsp_distance, gams_name, Node,
    Route, RowTransition, solve_empty_row,
    RowTransitions as RT,
    split_drpp_row, all_the_same_head)

from ..linear.single_row_algorithm import convert_to_steiner_row, undo_steiner_graph

def nx_shortest_path(D : DiGraph, v : str, u : str) -> tuple[list[str],int]:
    segment = nx.shortest_path(D, v, u, weight='weight')
    segment_cost = nx.shortest_path_length(D, v, u, weight='weight')
    return segment, round(segment_cost) 

def steiner_atsp_bruteforce(
        required_nodes : set[str], 
        start : str,
        shortest_path_func : Callable[[str,str], tuple[list[str],int]]
        ) -> tuple[list[list[str]], int]:
    """
    Enumeration of all optimal solutions.
    required_nodes: set of nodes that must be visited
    start: starting node (must be in required_nodes)
    shortest_path_func: function to compute shortest path between two nodes
    Returns: (list_of_paths, min_cost)
    """
    assert start in required_nodes, "Start must be in required_nodes"
    min_cost : int = sys.maxsize
    solutions : list[list[str]] = []
    # Generate all permutations of required nodes, excluding start
    others = [node for node in required_nodes if node != start]
    for perm in itertools.permutations(others):
        seq = [start] + list(perm) + [start]
        # Build the walk, expanding via shortest paths between required nodes
        cost : int = 0
        walk : list[str] = [seq[0]]
        valid = True
        for i in range(1, len(seq)):
            try:
                v = seq[i-1]
                u = seq[i]
                segment, segment_cost = shortest_path_func(v, u)
                cost += round(segment_cost)
                walk += segment[1:]
            except nx.NetworkXNoPath:
                valid = False
                break
        if valid:
            if cost < min_cost:
                min_cost = cost
                solutions = [walk]
            elif cost == min_cost:
                solutions.append(walk)
    return solutions, min_cost

def generate_steiner_digraph(drpp_row : DrppRow, 
                             tr : RowTransition) -> DiGraph:
    assert tr != RT.Balanced()
    stsp_row = convert_to_steiner_row(drpp_row)
    arcs = [(gams_name(arc.x), gams_name(arc.y), arc.distance) 
            for arc in stsp_row.arcs]
    a1 = gams_name(drpp_row.a1())
    a2 = gams_name(drpp_row.a2())
    k = tr.visits
    if tr == RT.NtoN():
        arcs.extend([('v0', a1, 0), (a1, 'v0', 0)])

    elif tr == RT.StoS():
        arcs.extend([('v0', a2, 0), (a2, 'v0', 0)])

    elif tr == RT.StoN(k):
        arcs.extend([('v0', a2, 0), (a1, 'v0', 0)])        
        for i in range(1, k):
            arcs.extend([(f'dummy{i}', a2, 0), (a1, f'dummy{i}', 0)])        

    elif tr == RT.NtoS(k):
        arcs.extend([('v0', a1, 0),(a2, 'v0', 0)])          
        for i in range(1, k):
            arcs.extend([(f'dummy{i}', a1, 0), (a2, f'dummy{i}', 0)])        
    else: 
        raise ValueError(f"Unknown transition type: {tr}")
    D = DiGraph()
    D.add_weighted_edges_from(arcs)
    return D

def convert_path_to_route(path : list[str], drpp_row : DrppRow) -> Route:
    
    gams_name_to_node = {gams_name(node): node for node in drpp_row.nodes}

    # Remove starting and ending 'v0'
    assert path[0] == 'v0' and path[-1] == 'v0', "Path must start and end with 'v0'"
    path_str = path[1:-1]  # [s for s in path if s != 'v0']

    # Construct arcs for SteinerRow
    arcs_stsp : list[ArcSTSP] = []
    for i in range(1, len(path_str)):
        x = path_str[i-1]
        y = path_str[i]
        if x.startswith('dummy') or y.startswith('dummy'):  
            continue  # skip dummy nodes in arc construction
        else:
            v = gams_name_to_node[x]
            u = gams_name_to_node[y]
            dist = calc_stsp_distance(v,u, drpp_row.cols)
            arcs_stsp.append(ArcSTSP(v, u, dist))
    cost_stsp = walk_distance(arcs_stsp)

    converted_stsp = SteinerRow(drpp_row.nodes, arcs_stsp, drpp_row.cols)
    arcs_drpp = undo_steiner_graph(converted_stsp)
    cost_drpp = walk_distance(arcs_drpp)
    assert cost_drpp == cost_stsp

    return Route(arcs_drpp, cost_drpp)

def create_D_without_dummies(D_stsp : DiGraph, k : int) -> DiGraph:
    """ Remove 'v0' to prevent it from being used as intermediate node """
    D_without_dummies = D_stsp.copy()
    if 'v0' in D_without_dummies:
        D_without_dummies.remove_node('v0')  
    for i in range(1, k):
        dummy = f'dummy{i}'
        if dummy in D_without_dummies:
            D_without_dummies.remove_node(dummy)
    return D_without_dummies

def solve_drpp_base(drpp_row : DrppRow, tr : RowTransition) ->  list[Route]:
    D_stsp = generate_steiner_digraph(drpp_row, tr)
    D_without_dummies = create_D_without_dummies(D_stsp, tr.visits)
    start = 'v0'
    required_nodes = {start} | {gams_name(node) for node in drpp_row.required_nodes()}

    for i in range(1, tr.visits):
        required_nodes.add(f'dummy{i}')

    def my_shortest_path(v : str, u : str) -> tuple[list[str], int]:
        if v != 'v0' and u != 'v0' and \
            not v.startswith('dummy') and not u.startswith('dummy'):
            return nx_shortest_path(D_without_dummies, v, u)
        else:
            return nx_shortest_path(D_stsp, v, u)
   
    paths, min_cost = steiner_atsp_bruteforce(required_nodes, start, my_shortest_path)
    routes = [convert_path_to_route(path, drpp_row) for path in paths]
    for route in routes:
        assert route.cost == min_cost
    return routes

def solve_drpp_patch(drpp_row : DrppRow) -> list[Route]:
    drpp_a1, drpp_a2 = split_drpp_row(drpp_row)
    
    sol_a1 = solve_drpp_base(drpp_a1, RT.NtoN())[0] # take the first solution
    sol_a2 = solve_drpp_base(drpp_a2, RT.StoS())[0] # take the first solution

    split_arcs = sol_a1.arcs + sol_a2.arcs
    split_cost = sol_a1.cost + sol_a2.cost

    sol_NtoN = solve_drpp_base(drpp_row, RT.NtoN())[0]
    sol_StoS = solve_drpp_base(drpp_row, RT.StoS())[0]

    if sol_NtoN.cost < split_cost:
        return [sol_NtoN]
    
    if sol_StoS.cost < split_cost:
        return [sol_StoS]

    return [Route(split_arcs, split_cost)]

def solve_balanced(drpp_row : DrppRow, solver) -> list[Route]:
    nodes = drpp_row.required_nodes()
    if all_the_same_head(nodes, drpp_row.a1()):
        return solver(drpp_row, RT.StoS())
    elif all_the_same_head(nodes, drpp_row.a2()):
        return solver(drpp_row, RT.NtoN())
    else:
        # NtoN or StoS could be chosen here
        return solver(drpp_row, RT.NtoN()) 

def solve_drpp(drpp_row : DrppRow, tr : RowTransition) -> list[Route]:
    k = tr.visits
    if tr == RT.NtoN(): return solve_drpp_base(drpp_row, tr)
    elif tr == RT.StoS(): return solve_drpp_base(drpp_row, tr)
    elif tr == RT.NtoS(k): return solve_drpp_base(drpp_row, tr)
    elif tr == RT.StoN(k): return solve_drpp_base(drpp_row, tr)
    elif tr == RT.Patch(): return solve_drpp_patch(drpp_row)
    elif tr == RT.Balanced(): return solve_balanced(drpp_row, solve_drpp_base)
    else:
        raise ValueError(f"Unknown transition type {tr}")

def solve_optimal_tour_BF_all(drpp_row : DrppRow,  
                        transition : RowTransition) -> list[Route]:
    """ create all possible solutions """
    if drpp_row.is_empty():
        return [solve_empty_row(drpp_row, transition)]
    else:
        return solve_drpp(drpp_row, transition)
    
class SingleRowAlgorithmBF:
    @staticmethod
    def OptimalTourBF(drpp_row : DrppRow,  
                      transition : RowTransition) -> Route:
        """ returns only the first solution """
        all_solutions = solve_optimal_tour_BF_all(drpp_row, transition)
        return all_solutions[0]
