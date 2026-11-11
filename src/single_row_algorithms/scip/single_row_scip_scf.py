# single_row_scip_scf.py
from dataclasses import dataclass
from pyscipopt import Model, quicksum as Sum, Variable
from typing import Any

from ..core import (split_drpp_row, undo_steiner,
    Arc, ArcDRPP, ArcSTSP, DrppRow, 
    DrppRow, Node, Request, Route, 
    SingleRowProblem, RowTransitions as RT, all_the_same_head, 
    calc_stsp_distance, walk_distance)

type ArcCostDict = dict[tuple[str,str], int]
""" a sparce cost matrix """

@dataclass(frozen=True)
class SteinerATSP:
    """ Steiner Asymmetric Traveling Salesman Problem """
    cost : ArcCostDict
    all_nodes : list[str]
    required_nodes : list[str]

    def non_required_nodes(self) -> list[str]:
        return [n for n in self.all_nodes if n not in self.required_nodes]
    
    def tails(self, i : str) -> list[str]:
        """ delta_plus : the set of arcs in A whose tail is in S
            and whose head is in V \\ S """
        return [j for j in self.all_nodes if self.valid_arc(i,j)]

    def heads(self, j : str) -> list[str]:
        """ delta_minus : the set of arcs in A whose head is in S
            and whose tail is in V \\ S """    
        return [i for i in self.all_nodes if self.valid_arc(i,j)]
    
    def valid_arc(self, i : str, j : str) -> bool:
        return i != j and (i,j) in self.cost

def create_cost_dict(row : DrppRow, 
                     problem : SingleRowProblem, 
                     node_to_str : dict[Node,str]) -> ArcCostDict:

    depot = str(0) # zero is always a dummy depot node
    a1 = str(1)
    a2 = str(len(row.nodes))
    k = problem.transition.visits

    cost_dict = {(node_to_str[x], node_to_str[y]): calc_stsp_distance(x, y, row.cols) 
                  for x in row.nodes for y in row.nodes if x != y}    

    if problem.transition == RT.StoS():
        cost_dict.update({(depot, a2): 0, (a2, depot): 0})
    
    elif problem.transition == RT.NtoN():
        cost_dict.update({(depot, a1): 0, (a1, depot): 0})
    
    elif problem.transition == RT.NtoS(k):
        cost_dict.update({(depot, a1): 0, (a2, depot): 0})
        #for i in range(1, k):
        #    cost_dict.update({(f'dummy{i}', a1): 0, (a2, f'dummy{i}'): 0})
    
    elif problem.transition == RT.StoN(k):
        cost_dict.update({(depot, a2): 0, (a1, depot): 0})
        #for i in range(1, k):
        #    cost_dict.update({(f'dummy{i}', a2): 0, (a1, f'dummy{i}'): 0})
    
    elif problem.transition == RT.Balanced():
        if all_the_same_head(row.nodes, problem.start):
            s = node_to_str[problem.start]
            if s == a1: cost_dict.update({(depot, a2): 0, (a2, depot): 0})
            if s == a2: cost_dict.update({(depot, a1): 0, (a1, depot): 0})
        else:
            # does not matter if a1 or a2 start
            cost_dict.update({(depot, a1): 0, (a1, depot): 0})
    else:
        raise NotImplementedError(problem.transition)
    
    return cost_dict

@dataclass(frozen=True)
class ModelData:
    x : dict[tuple[str,str], Any]
    f : dict[tuple[str,str], Any]
    true_z : Any
    arcs_used : Any

def create_Steiner_SCF_model(problem : SteinerATSP) -> tuple[Model, ModelData]:
    m = Model("steiner scf")
    x : dict[tuple[str,str], Variable] = {}
    f : dict[tuple[str,str], Variable] = {}
    for i in problem.all_nodes:
        for j in problem.all_nodes:
            if problem.valid_arc(i,j):
                #x[i,j] = m.addVar(vtype="binary", name=f"x({i},{j})")
                x[i,j] = m.addVar(vtype="integer", name=f"x({i},{j})")
                f[i,j] = m.addVar(vtype="continuous", 
                            lb = 0, 
                            ub = len(problem.required_nodes) - 1, 
                            name=f"f({i},{j})")
    
    true_z = m.addVar(vtype="C", name="true_z")  
    arcs_used = m.addVar(vtype="C", name="arcs_used")  

    # (SCF 23)
    m.addCons( true_z == Sum(problem.cost[i, j] * x[i, j] for (i, j) in x)) 
    m.addCons( arcs_used == Sum(x[i, j] for (i, j) in x))  

    m.setObjective(true_z + arcs_used, "minimize") 
    
    for i in problem.required_nodes: # (SCF 24)
        m.addCons( Sum(x[i,t] for t in problem.tails(i)) >= 1 ) 
    
    for i in problem.all_nodes: # (SCF 25)
        m.addCons(Sum(x[i,t] for t in problem.tails(i)) ==  
                Sum(x[h,i] for h in problem.heads(i)) )
    
    for i in problem.required_nodes[1:]: # (SCF 26)
        m.addCons(Sum( f[h,i] for h in problem.heads(i) ) - 
                Sum( f[i,t] for t in problem.tails(i) ) == 1)
    
    for i in problem.non_required_nodes(): # (SCF 27)
        m.addCons( 
            Sum( f[h,i] for h in problem.heads(i)) -
            Sum( f[i,t] for t in problem.tails(i)) == 0)
    
    for (i,j) in x: # (SCF 28)
        m.addCons(f[i,j] <= (len(problem.required_nodes) - 1) * x[i,j]) 

    return m, ModelData(x, f, true_z, arcs_used)

def generate_SCF_route(model : Model, 
                       drpp_row : DrppRow, 
                       str_to_node : dict[str, Node],
                       data : ModelData) -> Route: 
    
    # make the STSP arcs
    arcs_stsp : list[ArcSTSP] = []  
    for (i,j) in data.x:
        assert isinstance(i, str) and isinstance(j, str)
        if model.getVal(data.x[i,j]) > 0.5: 
            
            #print(f"i,j = {i},{j}, x[i,j] = {model.getVal(data.x[i,j])}")
            
            if i.startswith("dummy") or j.startswith("dummy"):
                # ignore dummy nodes
                continue
            if i != "0" and j != "0":
                node_i = str_to_node[i]
                node_j = str_to_node[j]
                dist = calc_stsp_distance(node_i,node_j, drpp_row.cols)
                count = round(model.getVal(data.x[i,j]))
                for _ in range(count):
                    arcs_stsp.append( Arc(node_i,node_j, dist) )

    # convert to DRPP arcs                
    arcs_drpp : list[ArcDRPP] = [] 
    for arc_steiner in arcs_stsp:
        for arc_drpp in undo_steiner(arc_steiner, drpp_row.cols):
            arcs_drpp.append(arc_drpp)
    
    obj_value = round(model.getVal(data.true_z)) 
    distance = walk_distance(arcs_drpp)
    assert distance == obj_value, f"{distance} != {obj_value}"

    return Route(arcs_drpp, distance)

def solve_scf_base(drpp_row : DrppRow, problem : SingleRowProblem) -> Route:
    assert problem.transition != RT.Patch()
    row_idx = drpp_row.nodes[0].row

    # integer format of nodes
    all_nodes_int = list(range(0, len(drpp_row.nodes)+1))
    # for example, [0,2,3,4] are required, [1,5] are non-required.
    required_nodes_int = [0] + all_nodes_int[2:-1] 

    # string format of nodes
    all_nodes_str = [str(i) for i in all_nodes_int]
    required_nodes_str = [str(i) for i in required_nodes_int]        

    #if problem.transition.visits >= 2:
    #    for i in range(1, problem.transition.visits):
    #        required_nodes_str.append(f"dummy{i}")
    #        all_nodes_str.append(f"dummy{i}")        

    str_to_node : dict[str,Node] = {}
    str_to_node["0"] = Node(row_idx, 0, Request.Start)  # depot
    for i in range(1, len(drpp_row.nodes)+1):
        str_to_node[str(i)] = drpp_row.nodes[i-1]

    #if problem.transition.visits >= 2:
    #    for i in range(1, problem.transition.visits):
    #        str_to_node[f"dummy{i}"] = Node(row_idx, i, Request.Start)   # i was 0

    node_to_str : dict[Node,str] = {v:k for k,v in str_to_node.items()}
    cost = create_cost_dict(drpp_row, problem, node_to_str)
    
    stsp_problem = SteinerATSP(cost, all_nodes_str, required_nodes_str)
    
    model, data = create_Steiner_SCF_model(stsp_problem) 

    depot = str(0)
    a1 = str(1)
    a2 = str(len(stsp_problem.all_nodes)-1)

    k = problem.transition.visits

    if problem.transition == RT.NtoS(k):
        model.addCons( data.x[depot,a1] == k)
        model.addCons( data.x[a2,depot] == k)

    if problem.transition == RT.StoN(k):
        model.addCons( data.x[a1, depot] == k)
        model.addCons( data.x[depot,a2] == k)

    model.hideOutput() 
    model.optimize() 
    
    if model.getStatus() == "infeasible": 
        #raise NotImplementedError("infeasible")
        return Route([], -1)
    
    return generate_SCF_route(model, drpp_row, str_to_node, data) 

def solve_scf_patch(drpp_row : DrppRow) -> Route:
    scf1, scf2 = split_drpp_row(drpp_row)
    p_NtoN = SingleRowProblem(scf1.nodes, scf1.a1(), scf1.a1(), RT.NtoN())
    p_StoS = SingleRowProblem(scf2.nodes, scf2.a2(), scf2.a2(), RT.StoS())
    sol_a1 = solve_scf_base(scf1, p_NtoN) 
    sol_a2 = solve_scf_base(scf2, p_StoS) 
    split_arcs = sol_a1.arcs + sol_a2.arcs
    split_cost = sol_a1.cost + sol_a2.cost

    x_NtoN = SingleRowProblem(drpp_row.nodes, drpp_row.a1(), drpp_row.a1(), RT.NtoN())
    sol_NtoN = solve_scf_base(drpp_row, x_NtoN)

    x_StoS = SingleRowProblem(drpp_row.nodes, drpp_row.a2(), drpp_row.a2(), RT.StoS())
    sol_StoS = solve_scf_base(drpp_row, x_StoS)

    if sol_NtoN.cost < split_cost:
        return sol_NtoN
    
    if sol_StoS.cost < split_cost:
        return sol_StoS

    return Route(split_arcs, split_cost)

def solve_steiner_SCF_model(drpp_row : DrppRow, problem : SingleRowProblem) -> Route:
    tr = problem.transition
    if tr == RT.NtoN(): return solve_scf_base(drpp_row, problem)
    if tr == RT.StoS(): return solve_scf_base(drpp_row, problem)
    if tr == RT.NtoS(tr.visits): return solve_scf_base(drpp_row, problem)
    if tr == RT.StoN(tr.visits): return solve_scf_base(drpp_row, problem)
    if tr == RT.Patch(): return solve_scf_patch(drpp_row)
    if tr == RT.Balanced(): return solve_scf_base(drpp_row, problem)
    raise ValueError(f"Unknown transition type: {tr}, type: {type(tr)}")

