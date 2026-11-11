# single_row/single_row_gg.py
"""
The GG single-row algorithm,
"""
from typing import Callable

from sympy import Symbol, integrate, Matrix, zeros

from touropt.single_row.core.base import (
    delete_self_loops, get_required_arcs, patch_two_subtours, split_components)

from ..core import (
    Arc,ArcDRPP, ArcSTSP, DrppRow, Request, 
    Route, RowTransition, Node, 
    SingleRowProblem, RowTransitions as RT, 
    calc_stsp_distance, create_problem, solve_empty_row, undo_steiner,
    split_drpp_row, walk_distance)

from .gg64_tsp import (Job, step_P1, gg64_solve, calculate_beta, Beta)

def node_to_job(node : Node, a1_col : int, a2_col : int) -> Job:
    match node.type:
        case Request.S1: return Job(0, a1_col, node.col, node)
        case Request.R1: return Job(0, node.col, a1_col, node)
        case Request.S2: return Job(0, a2_col, node.col, node)
        case Request.R2: return Job(0, node.col, a2_col, node)
        case _: raise ValueError(f"Unknown type {node.type}")

def GG_NtoN_or_StoS(drpp_row : DrppRow, start : Node) -> list[Job]:
    a1,a2 = drpp_row.a1_col, drpp_row.a2_col
    req_nodes = drpp_row.required_nodes()
    assert len(req_nodes) >= 1

    a1_all = all([node.head() == 1 for node in req_nodes])
    a2_all = all([node.head() == 2 for node in req_nodes])

    jobs = [ node_to_job(node, a1, a2) for node in req_nodes ]
    if a2_all and start.type == Request.A1: jobs.append( Job(0, a1, a1, start))        
    if a1_all and start.type == Request.A2: jobs.append( Job(0, a2, a2, start))
    return jobs # unindexed and unsorted

def GG_k_visits(drpp_row: DrppRow, problem : SingleRowProblem) -> list[Job]:
    tr = problem.transition
    k = tr.visits
    assert k >= 1
    a1, a2 = drpp_row.a1_col, drpp_row.a2_col
    req_nodes = drpp_row.required_nodes()
    assert len(req_nodes) >= 1
    jobs = [node_to_job(node, a1, a2) for node in req_nodes]
    for _ in range(k): 
        if tr == RT.NtoS(k): # from a² to a¹, start (a¹)
            jobs.append(Job(0, a2, a1, problem.start)) 
        elif tr == RT.StoN(k): # from a¹ to a², start (a²)
            jobs.append(Job(0, a1, a2, problem.start)) 
        else: 
            raise ValueError(f"Unknown transition {tr}")
    return jobs

# used outside of gg64 tsp
def create_gg_matrix_stsp(jobs : list[Job], cols) -> Matrix:
    """ gg64, using STSP distances """
    n = len(jobs)
    matrix = zeros(n,n)
    for i in range(n):
        for j in range(n):
            x = jobs[i].node  # type: ignore
            y = jobs[j].node  # type: ignore
            assert x is not None and y is not None
            matrix[i,j] = calc_stsp_distance(x, y, cols)
    return matrix

def create_gg_matrix_stsp_k_visits(table1 : list[Job], 
                              start : Node, 
                              end : Node, 
                              cols : int, 
                              is_dummy : list[bool]) -> Matrix:
    """
    GG matrix for k-visit transitions (k >= 2).
    `table1` must be the output of `step_P1(jobs)` 
    (jobs sorted by b, with 1-based re-assigned indices).  
    Dummy jobs are identified by the signature of their (a, b) pair.
    """
    n = len(table1)
    m = len(is_dummy)
    assert n == m, f"Length of table ({n}) must match length of is_dummy ({m})"
    matrix = zeros(n, n)
    for i in range(n):
        for j in range(n):
            x : Node = table1[i].node # type: ignore
            y : Node = table1[j].node # type: ignore
            if not is_dummy[i] and not is_dummy[j]: # real -> real
                matrix[i, j] = calc_stsp_distance(x, y, cols) 
            elif not is_dummy[i]: # real -> dummy
                matrix[i, j] = calc_stsp_distance(x, end, cols) 
            elif not is_dummy[j]: # dummy -> real
                matrix[i, j] = calc_stsp_distance(start, y, cols) 
            else: # dummy -> dummy
                matrix[i, j] = calc_stsp_distance(start, end, cols)
    return matrix

def make_beta_from_matrix(c : Matrix):
    """
    Beta calculator derived from the cost matrix. \n
    c_phi(<i,i+1>) = c[i, phi(i+1)] + c[i+1, phi(i)] - c[i, phi(i)]   - c[i+1, phi(i+1)]
    """
    def calc_beta(table, phi, i, _int_func):
        j_i   = phi.array_form[i]
        j_ip1 = phi.array_form[i + 1]
        diff = (c[i, j_ip1] + c[i + 1, j_i] - c[i, j_i] - c[i + 1, j_ip1]) # type: ignore
        return Beta(i, int(diff))
    return calc_beta

def build_is_dummy(table0 : list[Job],
                   drpp_row : DrppRow,  
                   transition : RowTransition) -> list[bool]:
    a1, a2 = drpp_row.a1_col, drpp_row.a2_col
    if transition == RT.NtoS(transition.visits): # dummy: a=a², b=a¹    
        return [(job.a, job.b) == (a2, a1) for job in table0]
    elif transition == RT.StoN(transition.visits): # dummy: a=a¹, b=a²
        return [(job.a, job.b) == (a1, a2) for job in table0]
    else:
        raise ValueError("Unknown transition type")

def build_is_dummy_by_tour(tour0, table0, drpp_row, transition) -> list[bool]:
    a1, a2 = drpp_row.a1_col, drpp_row.a2_col
    if transition == RT.NtoS(transition.visits):
        return [(table0[i].a, table0[i].b) == (a2, a1) for i in tour0]
    elif transition == RT.StoN(transition.visits):
        return [(table0[i].a, table0[i].b) == (a1, a2) for i in tour0]
    else:
        raise ValueError("Unknown transition type")

def rotate_list(lista : list, first : int) -> list:
    """ Rotate a list so that the element 
        at index `first` becomes the first element. """
    return lista[first:] + lista[:first]

def get_block(rotated_tour0 : list[int], 
            rotated_dummy_pos : list[int], 
            i : int, k : int) -> list[int]:
    """ block of non-dummy jobs between two consecutive dummies """
    # the next index after one of the dummies
    block_start = rotated_dummy_pos[i] + 1 
    # the next dummy
    block_end   = rotated_dummy_pos[(i + 1) % k] 

    if block_start < block_end:  
        return rotated_tour0[block_start:block_end]
    elif block_start > block_end:  
        return rotated_tour0[block_start:] + rotated_tour0[:block_end]
    else: # block_start == block_end (no non-dummy jobs in this block)
        return [] # empty traversal
        
# deepseek
def convert_tour_to_arcs_k(tour0 : list[int], 
                           table0 : list[Job], 
                           k : int,
                           start : Node, end : Node, 
                           drpp_row : DrppRow,
                           transition : RowTransition):
    """
    Convert a GG tour (with k dummies) into DRPP arcs.

    Each maximal block of non-dummy jobs between two consecutive
    dummies is one traversal of the row from `start` to `end`.
    """
    # determine which jobs are dummies based on the tour and the transition
    is_dummy = build_is_dummy_by_tour(tour0, table0, drpp_row, transition)
    dummy_pos = [i for i, value in enumerate(is_dummy) if value == True]
    assert len(dummy_pos) == k

    # rotate the tour so that the first dummy is at the beginning
    rotated_tour0    = rotate_list(tour0, dummy_pos[0])
    rotated_is_dummy = rotate_list(is_dummy, dummy_pos[0])
    rotated_dummy_pos = [i for i, value in enumerate(rotated_is_dummy) if value == True]
    assert len(rotated_dummy_pos) == k

    arcs_drpp = []
    for i in range(k):
        block = get_block(rotated_tour0, rotated_dummy_pos, i, k)
        real_jobs = [table0[i] for i in block] 

        prev : Node = start
        for job in real_jobs:
            assert isinstance(job.node, Node)
            dist = calc_stsp_distance(prev, job.node, drpp_row.cols)
            arcs_drpp += undo_steiner(ArcSTSP(prev, job.node, dist), drpp_row.cols)
            prev = job.node
        dist = calc_stsp_distance(prev, end, drpp_row.cols)
        arcs_drpp += undo_steiner(ArcSTSP(prev, end, dist), drpp_row.cols)

    return arcs_drpp

def create_jobs_from_drpp_row(drpp_row : DrppRow, 
                              problem : SingleRowProblem) -> list[Job]:
    """ works for gg 1964 and kabadi 2002 
        all the jobs have i = 0"""
    k = problem.transition.visits
    if problem.transition == RT.NtoN() or \
       problem.transition == RT.StoS():
        return GG_NtoN_or_StoS(drpp_row, problem.start)
    elif problem.transition == RT.NtoS(k) or \
         problem.transition == RT.StoN(k):
        return GG_k_visits(drpp_row, problem)
    else:
        raise NotImplementedError("Unknown transition type")

def solve_gg_base_k(drpp_row : DrppRow, transition : RowTransition) -> Route:
    k = transition.visits
    assert k >= 2

    if drpp_row.is_empty():
        return solve_empty_row(drpp_row, transition)

    problem = create_problem(drpp_row, transition)

    jobs = create_jobs_from_drpp_row(drpp_row, problem)
    
    # Sort by b once, then build the matrix from the sorted list so that
    # matrix indices match the indices used by `phi`.
    table0  = step_P1(jobs)
    is_dummy = build_is_dummy(table0, drpp_row, transition)

    matrix = create_gg_matrix_stsp_k_visits(
        table0, problem.start, problem.end, drpp_row.cols, is_dummy)

    beta_calc = make_beta_from_matrix(matrix)

    # `solve` internally calls step_P1 again on `jobs`, producing the same
    # `table`, so indices in `phi` match the matrix indices.
    tour = gg64_solve(jobs, beta_calc, None)  # type: ignore
    tour0 : list[int] = tour.full_cyclic_form[0]

    arcs = convert_tour_to_arcs_k(
        tour0, table0, k,
        problem.start, problem.end, drpp_row, transition)

    cost = walk_distance(arcs)
    return Route(arcs, cost)

##########################################

def make_beta_from_jobs(
        start: Node,
        end:   Node,
        cols:  int,
        is_dummy: list[bool]) -> Callable:
    """
    Beta calculator derived directly from job distances, without
    materialising the full cost matrix.

        c_phi(<i,i+1>) = c[i, phi(i+1)] + c[i+1, phi(i)]
                       - c[i, phi(i)]   - c[i+1, phi(i+1)]

    `is_dummy[k]` tells whether the k-th entry of the (step_P1-sorted)
    table is a dummy job, exactly as in `create_gg_matrix_stsp_k_visits`.
    """
    def cst(table: list[Job], a: int, b: int) -> float:
        # matches create_gg_matrix_stsp_k_visits[i, j]
        if not is_dummy[a] and not is_dummy[b]:   # real -> real
            return calc_stsp_distance(table[a].node, table[b].node, cols) # type: ignore
        elif not is_dummy[a]:                     # real -> dummy
            return calc_stsp_distance(table[a].node, end, cols) # type: ignore
        elif not is_dummy[b]:                     # dummy -> real
            return calc_stsp_distance(start, table[b].node, cols) # type: ignore
        else:                                     # dummy -> dummy
            return calc_stsp_distance(start, end, cols)

    def calc_beta(table, phi, i, _int_func):
        j_i   = phi.array_form[i]
        j_ip1 = phi.array_form[i + 1]
        diff = (cst(table, i,     j_ip1)
              + cst(table, i + 1, j_i)
              - cst(table, i,     j_i)
              - cst(table, i + 1, j_ip1))
        return Beta(i, int(diff))
    return calc_beta

def solve_gg_base_k_nlogn(drpp_row : DrppRow, transition : RowTransition) -> Route:
    k = transition.visits
    assert k >= 2

    if drpp_row.is_empty():
        return solve_empty_row(drpp_row, transition)

    problem = create_problem(drpp_row, transition)
    jobs    = create_jobs_from_drpp_row(drpp_row, problem)

    # Sort by b once so indices used by `phi` match those used by
    # `is_dummy` inside the beta calculator.
    table0   = step_P1(jobs)
    is_dummy = build_is_dummy(table0, drpp_row, transition)

    # beta_calc only needs distances – no matrix needed.
    beta_calc = make_beta_from_jobs(
        problem.start, problem.end, drpp_row.cols, is_dummy)

    tour  = gg64_solve(jobs, beta_calc, None) # type: ignore
    tour0 = tour.full_cyclic_form[0]

    arcs = convert_tour_to_arcs_k(
        tour0, table0, k,
        problem.start, problem.end, drpp_row, transition)

    return Route(arcs, walk_distance(arcs))

##########################################

def undo_steiner_jobs(jobs : list[Job], cols : int) -> list[ArcDRPP]:
    assert len(jobs) > 0
    assert isinstance(jobs, list)
    assert isinstance(jobs[0], Job)
    ret = []
    n = len(jobs) - 1
    for i in range(n+1):
        if i < n:
            x = jobs[i].node
            y = jobs[i+1].node
        else:
            x = jobs[n].node
            y = jobs[0].node
        assert x is not None and y is not None         
        dist = calc_stsp_distance(x,y,cols)
        arc = ArcSTSP(x,y,dist)
        drpp_arcs = undo_steiner(arc, cols)
        ret += drpp_arcs
    return ret

def _convert_tour_to_arcs_closed_route(tour0 : list[int], 
                                       jobs : list[Job], 
                                       cols : int) -> list[ArcDRPP]:
    return undo_steiner_jobs([ jobs[i] for i in tour0 ], cols)

def _find_dummy(tour0: list[int], table0: list[Job], job_a: int, job_b: int) -> int:
    assert 0 in tour0
    dummy_pos = None
    for pos, i in enumerate(tour0):
        job = table0[i]
        if job.a == job_a and job.b == job_b:
            dummy_pos = pos
            break
    assert dummy_pos is not None, "Dummy job not found in tour"    
    return dummy_pos

def _find_real_jobs(tour0: list[int], table0: list[Job], dummy_pos: int) -> list[Job]:
    """ Rotate so that the dummy is first, then drop it. """
    rotated = tour0[dummy_pos:] + tour0[:dummy_pos]
    real_indices = rotated[1:]  # skip the dummy
    return [table0[i] for i in real_indices]

def _build_arcs(start: Node, real_jobs: list[Job], end: Node, cols: int) -> list[ArcDRPP]:
    """ Build arcs: start -> real_jobs[0] -> ... -> real_jobs[-1] -> end """
    arcs: list[ArcDRPP] = []
    prev = start
    for job in real_jobs:
        assert job.node is not None
        dist = calc_stsp_distance(prev, job.node, cols)
        arcs += undo_steiner(ArcSTSP(prev, job.node, dist), cols)
        prev = job.node

    # Final arc: last real job -> end
    dist = calc_stsp_distance(prev, end, cols)
    arcs += undo_steiner(ArcSTSP(prev, end, dist), cols)
    return arcs    

# deepseek, modified
def _convert_tour_to_arcs_open_route(tour0: list[int],
                              table0: list[Job],
                              problem : SingleRowProblem,
                              cols: int,
                              start_col: int,
                              end_col : int) -> list[ArcDRPP]:
    """
    Convert a GG tour (with dummy) to DRPP arcs for the S->N or N->S transition.
    1. Locate the dummy in the cycle.
    2. Rotate the cycle so the dummy is first and drop it.
    3. Connect: start -> first real job -> ... -> last real job -> end.
    """
    dummy_pos = _find_dummy(tour0, table0, end_col, start_col)
    real_jobs = _find_real_jobs(tour0, table0, dummy_pos)
    arcs = _build_arcs(problem.start, real_jobs, problem.end, cols)
    return arcs

def my_integrate_slow(lb : int, ub : int):    
    x = Symbol('x')
    f,g = 1,1
    return integrate(f + g, (x, lb, ub))

def my_integrate_fast(lb : int, ub : int):    
    return 2 * (ub - lb)
    
def solve_gg_base_visits_1(drpp_row : DrppRow, transition : RowTransition) -> Route:
    assert transition.visits == 1
    if drpp_row.is_empty():
        return solve_empty_row(drpp_row, transition)

    problem = create_problem(drpp_row, transition)
    jobs = create_jobs_from_drpp_row(drpp_row, problem)
    table0 = step_P1(jobs)

    tour = gg64_solve(jobs, calculate_beta, my_integrate_fast)
    tour0 : list[int] = tour.full_cyclic_form[0] # 0-based index

    if transition == RT.NtoS(1):
        arcs = _convert_tour_to_arcs_open_route(tour0, table0, 
                problem, drpp_row.cols, 
                start_col = 0, end_col = drpp_row.cols + 1)
        return Route(arcs, walk_distance(arcs))
    
    elif transition == RT.StoN(1):
         arcs = _convert_tour_to_arcs_open_route(tour0, table0, 
                 problem, drpp_row.cols,
                 start_col = drpp_row.cols + 1, end_col = 0)
         return Route(arcs, walk_distance(arcs))
    
    elif transition == RT.NtoN() or transition == RT.StoS():
        arcs = _convert_tour_to_arcs_closed_route(tour0, table0, drpp_row.cols)
        return Route(arcs, walk_distance(arcs))
    else:
        raise ValueError(f"Unsupported transition: {transition}")

def solve_gg_no_patch(drpp_row):
    drpp_a1, drpp_a2 = split_drpp_row(drpp_row)
    sol_a1 = solve_gg_base_visits_1(drpp_a1, RT.NtoN())
    sol_a2 = solve_gg_base_visits_1(drpp_a2, RT.StoS())
    arcs = sol_a1.arcs + sol_a2.arcs
    return Route(arcs, sol_a1.cost + sol_a2.cost)

# deepseek, modified
def _join_balanced_tours(tour_a1 : Route, 
                         tour_a2 : Route, 
                         drpp_row : DrppRow) -> Route:
    """
    Merge two closed tours (a¹-tour and a²-tour) into a single closed
    tour by exchanging one closing arc from each with the cross arcs
    a¹→a² and a²→a¹.
    """
    arcs_drpp = list(tour_a1.arcs) + list(tour_a2.arcs)

    # dummy hack
    a1 = drpp_row.a1()
    a2 = drpp_row.a2()
    arcs_drpp += [Arc(a1, a1, 0)]
    arcs_drpp += [Arc(a2, a2, 0)]            

    # step 6 : patch the two unconnected subtours
    comp1, comp2 = split_components(arcs_drpp)
    required = get_required_arcs(drpp_row.nodes)
    patched = patch_two_subtours(comp1, comp2, required)
    distance = walk_distance(patched)  
    patched = delete_self_loops(patched)
    return Route(patched, distance)    

# deepseek
def solve_gg_balanced(drpp_row: DrppRow) -> Route:
    """
    Solve the balanced [0,0] transition.

    Both head nodes a¹ and a² are visited and the two subtours are
    connected for free.  We therefore:

      1. Split the row into the a¹-side and the a²-side.
      2. Solve each side independently with its natural closed
         transition:  N→N  for the a¹-side,  S→S  for the a²-side.
      3. Concatenate the two closed tours.  The natural a¹↔a² arcs of
         the DRPP row provide the free join between the two subtours.

    If only one side has requests, this reduces to (0,∅) or (∅,0)
    on that side.
    """
    drpp_a1, drpp_a2 = split_drpp_row(drpp_row)

    # Degenerate cases collapse to a single-sided transition.
    if drpp_a1.is_empty() and drpp_a2.is_empty():
        return solve_empty_row(drpp_row, RT.Balanced())

    # Solve independently, then merge.
    sol_a1 = solve_gg_base_visits_1(drpp_a1, RT.NtoN())
    sol_a2 = solve_gg_base_visits_1(drpp_a2, RT.StoS())
    ret = _join_balanced_tours(sol_a1, sol_a2, drpp_row)
    return ret

class SingleRowGG:
    @staticmethod
    def OptimalTourGG(drpp_row : DrppRow, transition : RowTransition) -> Route:
        """ Gilmore Gomory 1964 version """
        if drpp_row.is_empty():
            return solve_empty_row(drpp_row, transition)
        
        if transition == RT.Patch():
            return solve_gg_no_patch(drpp_row)

        if transition == RT.Balanced():
            return solve_gg_balanced(drpp_row)
        
        if transition.visits >= 2:
            return solve_gg_base_k_nlogn(drpp_row, transition)
        
        if transition.visits == 1:
            return solve_gg_base_visits_1(drpp_row, transition)

        raise ValueError("Unsupported transition or number of visits")

# def GG_NtoS_k(drpp_row: DrppRow, start: Node, end: Node, k: int) -> list[Job]:
#     """
#     Jobs for the (-k,k) transition: k traversals N -> S.

#     A dummy job J₀ is added to close the GG cycle:
#         a₀ = end_col   (a²)   -- where the dummy transition starts
#         b₀ = start_col (a¹)   -- where the dummy transition ends

#     The dummy's `node` is set to `start`, because the first real
#     transition (J₀ -> first real job) departs from `start`.
#     The final transition (last real job -> J₀) must be corrected
#     in post‑processing, because it should end at `end`.    
#     """
#     assert k >= 1
#     assert start.type == Request.A1 and end.type == Request.A2

#     a1, a2 = drpp_row.a1_col, drpp_row.a2_col
#     req_nodes = drpp_row.required_nodes()
#     assert len(req_nodes) >= 1

#     jobs = [node_to_job(node, a1, a2) for node in req_nodes]
#     for _ in range(k): 
#         jobs.append(Job(0, a2, a1, start)) # from a² to a¹, start (a¹)
#     return jobs

# def GG_StoN_k(drpp_row: DrppRow, start: Node, end: Node, k: int) -> list[Job]:
#     """
#     Jobs for the (k,-k) transition: k traversals S -> N.

#     Dummy job J₀:
#         a₀ = end_col   (a¹)   -- where the dummy transition starts
#         b₀ = start_col (a²)   -- where the dummy transition ends

#     node = start so that J₀ -> first real job departs from a².
#     The last transition (last real job -> J₀) is corrected in
#     post-processing to arrive at `end` (a¹).    
#     """
#     assert k >= 1
#     assert start.type == Request.A2 and end.type == Request.A1

#     a1, a2 = drpp_row.a1_col, drpp_row.a2_col
#     req_nodes = drpp_row.required_nodes()
#     assert len(req_nodes) >= 1

#     jobs = [node_to_job(node, a1, a2) for node in req_nodes]
#     for _ in range(k):
#         jobs.append(Job(0, a1, a2, start)) # from a¹ to a², start (a²)
#     return jobs
