# single_row/single_row_algorithm.py
from dataclasses import dataclass
from numpy import ndarray, zeros, array
from scipy.optimize import linear_sum_assignment

from ..core import (Arc, ArcDRPP, ArcSTSP, DrppRow, 
    Request, Node, calc_stsp_distance, delete_self_loops, get_end, 
    get_required_arcs, undo_steiner, walk_distance, 
    get_start, is_single_loop, number_connected_components, 
    patch_two_subtours, solve_empty_row, split_components, 
    Arc, Route, SteinerRow, 
    RowTransition, RowTransitions,
    calc_drpp_distance, calc_stsp_distance_arc, IntMatrix, solve_balanced)

type BoolMatrix = ndarray

@dataclass(frozen=True)
class AssignmentSolution:
    x    : BoolMatrix
    cost : int

def to_bool_matrix(cost : IntMatrix, 
                   row_ind : list, 
                   col_ind : list) -> BoolMatrix:
    rows, cols = len(cost), len(cost[0])
    ret = zeros( (rows, cols), dtype=int )
    for row in row_ind:
        col = col_ind[row]
        ret[row, col] = 1
    return ret     

def solve_linear_assignment(cost_matrix : IntMatrix) -> AssignmentSolution:
    arr = array(cost_matrix)
    row_i, col_i = linear_sum_assignment(arr)
    matrix = to_bool_matrix(cost_matrix, row_i, col_i)
    cost = arr[row_i, col_i].sum()
    return AssignmentSolution(matrix, cost)    

def convert_to_steiner_row(row : DrppRow) -> SteinerRow:
    """ Convert DRPP digraph into STSP digraph """
    f = lambda arc : ArcSTSP(arc.x, arc.y, 
                             calc_stsp_distance_arc(arc, row.cols))
    stsp_arcs = list( map(f, row.arcs ) )
    return SteinerRow(row.nodes, stsp_arcs, row.cols)
    
def cost_matrix_drpp(row : DrppRow) -> IntMatrix:
    assert type(row) == DrppRow
    matrix : IntMatrix = []
    for i in row.nodes:
        x : list[int] = []
        for j in row.nodes:
            arc_drpp = Arc(i,j, calc_drpp_distance(i,j))
            x.append( arc_drpp.distance )
        matrix.append( x )
    return matrix
    
def cost_matrix_stsp(row : SteinerRow) -> IntMatrix:
    assert type(row) == SteinerRow
    matrix : IntMatrix = []
    for i in row.nodes:
        x : list[int] = []
        for j in row.nodes:
            arc_drpp = Arc(i,j, calc_drpp_distance(i,j))
            dist_stsp = calc_stsp_distance_arc(arc_drpp, row.cols)
            x.append( dist_stsp )
        matrix.append( x )
    return matrix    

def cost_matrix_stsp_no_diagonals(row : SteinerRow) -> IntMatrix:
    matrix : IntMatrix = []
    for i in row.nodes:
        x : list[int] = []
        for j in row.nodes:
            if i != j:
                arc_drpp = Arc(i,j, calc_drpp_distance(i,j))
                dist_stsp = calc_stsp_distance_arc(arc_drpp, row.cols)
                x.append( dist_stsp )
            else:
                x.append( 0 )
        matrix.append( x )
    return matrix   

def undo_steiner_graph(row : SteinerRow) -> list[ArcDRPP]: 
    """ Convert Steiner TSP problem (STSP) to 
        Directed Rural Postman Problem (DRPP) """
    assert isinstance(row, SteinerRow)
    ret : list[ArcDRPP] = []
    for arc in row.arcs:
        # method 1
        ret += undo_steiner(arc, row.cols)
        # method 2
        #ret += undo_steiner_table(arc, row.cols)
    return ret

def is_IO_point(type_:Request) -> bool:
    #return type_ == Request.A1 or type_ == Request.A2
    return type_.value == "a1" or type_.value == "a2"

def set_left(row:SteinerRow, start:Request, k:int=1) -> list[Node]:
    assert is_IO_point(start)
    N1 = []
    for node in row.nodes:
        if not is_IO_point(node.type):
            N1.append(node)
        elif node.type == start:
            for _ in range(k):
                N1.append(node)
    return N1

def set_right(row:SteinerRow, end:Request, k:int=1) -> list[Node]:
    assert is_IO_point(end)
    N2 = []
    for node in row.nodes:
        if not is_IO_point(node.type):
            N2.append(node)
        elif node.type == end:
            for _ in range(k):
                N2.append(node)
    return N2

def cost_stsp_matrix(stsp_row : SteinerRow,
                     N1 : list[Node], 
                     N2 : list[Node]) -> IntMatrix:
    assert len(N1) == len(N2)
    matrix = []
    cols = stsp_row.cols
    for i in N1:
        matrix.append( [calc_stsp_distance(i,j,cols) for j in N2] )
    return matrix

def convert_solution_to_arcs(row : SteinerRow, 
                             N1 : list[Node], 
                             N2 : list[Node], 
                             sol : AssignmentSolution,
                             k : int = 1) -> list[ArcSTSP]:
    rows = len(sol.x) # type: ignore
    cols = len(sol.x[0])
    
    ret : list[ArcSTSP] = []
    for i in range(rows):
        for j in range(cols):
            if sol.x[i][j] == 1:
                n1 = N1[i]
                n2 = N2[j]
                drpp_arc = Arc(n1,n2, calc_drpp_distance(n1,n2))
                stsp_arc = Arc(n1,n2, 
                    calc_stsp_distance_arc(drpp_arc,  row.cols))
                ret.append( stsp_arc )
    
    return ret

def solve_bipartite(stsp_row : SteinerRow, 
                    start : Request, 
                    end : Request, 
                    visits : int = 1) -> list[ArcSTSP]:
    N1 = set_left(stsp_row, start, visits)
    N2 = set_right(stsp_row, end, visits)
    matrix = cost_stsp_matrix(stsp_row, N1, N2)
    sol_linear = solve_linear_assignment(matrix)
    stsp_arcs = convert_solution_to_arcs(stsp_row, N1, N2, sol_linear)
    return stsp_arcs

def solve_optimal_tour_linear(drpp_row : DrppRow, 
                              transition : RowTransition) -> Route:
    """ solve the single-row problem with the assignment problem """
    # Step 1 : construct a bipartite network
    stsp_row = convert_to_steiner_row(drpp_row)
    start = get_start(stsp_row.nodes, transition)
    end =   get_end(  stsp_row.nodes, transition)
    
    # step 1.5 : check if the multiple-visits are allowed.
    row_visits = transition.visits
    
    # step 2 : solve the assignment problem
    assignment_arcs = solve_bipartite(stsp_row, start.type, end.type, row_visits)
    
    # step 3 : convert assignment to a STSP arc
    steiner_row = SteinerRow(stsp_row.nodes, assignment_arcs, stsp_row.cols)
    
    # step 4 : convert the STSP into DRPP
    arcs_drpp = undo_steiner_graph(steiner_row)
    dist = walk_distance(arcs_drpp)  
    
    # step 5 : count the number of connected components
    comp = number_connected_components( arcs_drpp )

    # if transition == RowTransitions.Balanced():
    #     if is_single_loop(arcs_drpp):
    #         comp = 2

    if comp == 1:         
        arcs_drpp = delete_self_loops(arcs_drpp)          
        return Route(arcs_drpp, dist)
    elif comp == 2:
        if transition == RowTransitions.Patch():
            arcs_drpp = delete_self_loops(arcs_drpp)
            return Route(arcs_drpp, dist)
        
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
    raise Exception()
    
class SingleRowAlgorithm:
    @staticmethod
    def OptimalTour(drpp_row : DrppRow, 
                    transition : RowTransition) -> Route:
        if drpp_row.is_empty():
            return solve_empty_row(drpp_row, transition)
        if transition == RowTransitions.Balanced():
            return solve_balanced(drpp_row, solve_optimal_tour_linear)
        else:
            return solve_optimal_tour_linear(drpp_row, transition)
