# single_row_monge.py
""" the single-row Monge algorithm """
from ..core import (Arc, DrppRow, Node,
  Route, RowTransition, RowTransitions as RT, calc_drpp_distance,
  walk_distance, number_connected_components, is_single_loop,
  delete_self_loops, split_components, patch_two_subtours,
  get_start, get_end, get_required_arcs, solve_empty_row)

def solve_monge(required_arcs : list[Arc]) -> list[Arc]:
    """ algorithm M1 """
    n = len(required_arcs)
    orig = [arc.x for arc in required_arcs]
    dest = [arc.y for arc in required_arcs]
    
    orig.sort(key=lambda x: x.col)
    dest.sort(key=lambda x: x.col)

    ret : list[Arc] = []
    for i in range(0,n):
        head, tail = orig[i], dest[i]
        arc = Arc(tail, head, calc_drpp_distance(head, tail))
        if head.col != tail.col:
            ret.append( arc )
    return ret

def solve_monge_subproblem_path(required_arcs : list[Arc], 
                                start : Node, 
                                end : Node, 
                                visits : int) -> Route:
    """ algorithm M2 """
    """ This problem does not produce subtours due to dummy arc. """
    assert start != end
    assert visits >= 1
    dummy = Arc(end, start, 0)
    for _ in range(visits):
        required_arcs.append(dummy) # FIX THIS: modifying input list

    arcs_monge = solve_monge(required_arcs)
    arcs_monge += required_arcs
    
    for _ in range(visits):
        arcs_monge.remove(dummy)    
    return Route(arcs_monge, walk_distance(arcs_monge))  

def contains_start(arcs : list[Arc], start : Node) -> bool:
    return any(a.x.type == start.type or 
               a.y.type == start.type for a in arcs)

def solve_monge_subproblem_tour(
        required_arcs : list[Arc], 
        start : Node, 
        tr : RowTransition, 
        drpp_row : DrppRow) -> Route:
    """ algorithm M3.5, combine the two functions as a one """
    has_start = contains_start(required_arcs, start)
    arcs_monge : list[Arc]

    if has_start:
        arcs_monge = solve_monge(required_arcs)
        arcs_monge += required_arcs
    else:        
        dummy = Arc(start, start, 0)              
        required_arcs_with_dummy = required_arcs.copy()
        required_arcs_with_dummy += [dummy]

        arcs_monge = solve_monge(required_arcs_with_dummy)
        arcs_monge += required_arcs_with_dummy
    
    comp = number_connected_components(arcs_monge)
    
    if tr == RT.Balanced():
        if is_single_loop(arcs_monge):
            comp = 2

    if comp == 1:
        return Route(arcs_monge, walk_distance(arcs_monge))        
    elif comp == 2:
        if tr == RT.Patch():
            arcs_monge = delete_self_loops(arcs_monge)
            return Route(arcs_monge, walk_distance(arcs_monge)) 
        
        if has_start:
            a1 = drpp_row.a1()
            a2 = drpp_row.a2()
            arcs_monge += [Arc(a1, a1, 0)] 
            arcs_monge += [Arc(a2, a2, 0)]

        comp1, comp2 = split_components(arcs_monge)
        patched = patch_two_subtours(comp1, comp2, required_arcs)
        patched = delete_self_loops(patched)
        return Route(patched, walk_distance(patched)) 
    raise Exception("should not be here") 

def solve_optimal_tour_monge(drpp_row : DrppRow, 
                             tr : RowTransition) -> Route:
    """solve the single-row problem with permuted Monge matrices."""
    start = get_start(drpp_row.nodes, tr)
    end = get_end(drpp_row.nodes, tr)
    req_arcs = get_required_arcs(drpp_row.nodes)

    for k in range(1, tr.visits + 1): # FIX THIS
        if tr == RT.StoN(k) or tr == RT.NtoS(k):
            return solve_monge_subproblem_path(req_arcs, start, end, k)
        
    if tr == RT.NtoN() or tr == RT.StoS() or \
       tr == RT.Patch() or tr == RT.Balanced():
        return solve_monge_subproblem_tour(req_arcs, start, tr, drpp_row)
            
    raise NotImplementedError(f"should not be here: {tr}")

class SingleRowMonge:        
    @staticmethod
    def OptimalTourMonge(drpp_row : DrppRow, 
                         transition : RowTransition) -> Route:
        if drpp_row.is_empty():
            return solve_empty_row(drpp_row, transition)
        else:
            return solve_optimal_tour_monge(drpp_row, transition)
