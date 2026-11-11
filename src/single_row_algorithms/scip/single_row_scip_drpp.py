# single_row_scip_drpp.py
from dataclasses import dataclass
from pyscipopt import Model, quicksum as Sum, Variable

from enum import Enum
from ..core import Arc, DrppRow, Route, \
     all_the_same_head, calc_drpp_distance, \
     get_required_arcs, walk_distance, \
     Arc, SingleRowProblem, RowTransitions as RT, \
     all_the_same_head, gams_name

class SingleRowProblemType(Enum):
    SingleTour = 1
    Tour = 2
    Path = 3 
    Patch = 4 # two tours not connected
    
def deduce_problem_type(problem : SingleRowProblem) -> SingleRowProblemType:
    assert isinstance(problem, SingleRowProblem)
    if all_the_same_head( problem.nodes, problem.start ):
        if problem.transition == RT.StoS() and problem.start.head() == 2:
            return SingleRowProblemType.SingleTour
        elif problem.transition == RT.NtoN() and problem.start.head() == 1:
            return SingleRowProblemType.SingleTour
        elif problem.transition == RT.Balanced():
            return SingleRowProblemType.Tour
        elif problem.transition == RT.Patch():
            return SingleRowProblemType.Patch
        else:
            return SingleRowProblemType.Path
    else:
        # heterogeneous heads
        if problem.transition == RT.Patch():
            return SingleRowProblemType.Patch
        if problem.transition == RT.Balanced():
            return SingleRowProblemType.Tour
    
    if problem.start == problem.end:
        return SingleRowProblemType.Tour
    else:
        return SingleRowProblemType.Path 

@dataclass(frozen=True)
class ModelData:
    """ Solution data from the DRPP model """
    cost : dict[tuple[str, str], int]
    y : dict[tuple[str, str], Variable]
    true_z : Variable
    R : dict[tuple[str, str], int]

def create_DRPP_model(problem : SingleRowProblem, 
                      row : DrppRow) -> tuple[Model, ModelData]: 
    m = Model("Christofides DRPP") 
    
    nodes = [gams_name(i) for i in row.nodes] 
    required_arcs = get_required_arcs(row.nodes)

    # the distance matrix
    cost = { (gams_name(arc.x), gams_name(arc.y)) : 
            arc.distance for arc in row.arcs }
    
    R = {} # 1 if the arc is in required arcs, 0 otherwise
    for (i,j) in cost:
        R[i,j] = 0
    for arc in required_arcs:
        R[gams_name(arc.x), gams_name(arc.y)] = 1

    S = {} # if the arc is in non-required arcs
    for (i,j) in cost:
        S[i,j] = 1 if i != j else 0
    for arc in required_arcs:
        S[gams_name(arc.x), gams_name(arc.y)] = 0
    
    # 1 if arc is in the arc cut set, 0 otherwise
    K = { (gams_name(x), gams_name(y)) : int(x.head() != y.head())
            for x in row.nodes for y in row.nodes }

    type_ = deduce_problem_type(problem)

    match type_:
        case SingleRowProblemType.Path:
            i_dummy = gams_name(problem.end)
            j_dummy = gams_name(problem.start)
            cost[i_dummy,j_dummy] = 0 # from end to start a dummy
            R[i_dummy,j_dummy] = problem.transition.visits
            S[i_dummy,j_dummy] = 0 
        case SingleRowProblemType.Tour: pass
        case SingleRowProblemType.Patch: pass
        case SingleRowProblemType.SingleTour: pass

    true_z = m.addVar(vtype="C", name="true_z") 
    y = {}
    for i in nodes:
        for j in nodes:
            y[i,j] = m.addVar(vtype="integer",  
                            lb = 0.0, 
                            ub = problem.transition.visits,
                            name=f"y[{i},{j}]")
    
    m.addCons(true_z == Sum( cost[i,j] * (R[i,j] + S[i,j]*y[i,j])  
                            for i in nodes for j in nodes if i != j))
    
    for i in nodes:
        m.addCons( Sum(R[i,j] for j in nodes if i != j) + 
                   Sum(y[i,j]*S[i,j] for j in nodes if i != j) == \
                   Sum(R[j,i] for j in nodes if i != j) + \
                   Sum(y[j,i]*S[j,i] for j in nodes if i != j),
                   "balance")
    
    if type_ == SingleRowProblemType.Tour:
        m.addCons( Sum(K[i,j] * y[i,j] for (i,j) in y) >= 1, "cutset" ) 

    m.setObjective(true_z + Sum( y[i,j] for (i,j) in y), "minimize") 

    return m, ModelData(cost, y, true_z, R)   

def generate_DRPP_route(model : Model,
                        row : DrppRow, 
                        data : ModelData) -> Route:  
    str_to_node = { gams_name(i) : i for i in row.nodes }
    obj_value = round(model.getVal(data.true_z))    
    arcs : list[Arc] = []

    for (i,j) in data.y: # non-required arcs
        val : int = round( model.getVal(data.y[i,j]) ) 
        if val >= 1:
            ii = str_to_node[i]
            jj = str_to_node[j]
            dist = calc_drpp_distance(ii,jj)
            assert dist == data.cost[i,j]
            for _ in range(val):
                arcs.append( Arc(ii,jj, data.cost[i,j]) ) 
    
    for (i,j) in data.R: # required arcs
        if data.R[i,j] > 0:    
            ii = str_to_node[i]
            jj = str_to_node[j]
            dist = calc_drpp_distance(ii,jj)
            if data.cost[i,j] != 0: # removes dummy arcs
                assert dist == data.cost[i,j]
                arcs.append( Arc(ii,jj, data.cost[i,j]) )

    dist = walk_distance(arcs)
    assert dist == obj_value, f"{dist} != {obj_value}"
    return Route(arcs, dist)

def solve_Christofides_DRPP_model(problem : SingleRowProblem, 
                                  row : DrppRow) -> Route:
    model, data = create_DRPP_model(problem, row) 
    model.hideOutput() 
    model.optimize()
    status : str = model.getStatus() 
    if status == "optimal":
        return generate_DRPP_route(model, row, data) 
    elif status == "infeasible":
        print("infeasible: ", problem.transition, )
        return Route([],0)
    else:
        raise NotImplementedError(status) 
