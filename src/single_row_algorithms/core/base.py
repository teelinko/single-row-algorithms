# single_row_base.py
""" contains repeated basic definitions for single-row algorithms """
from dataclasses import dataclass
from enum import Enum
from typing import Callable, Literal
import sys
import networkx as nx

class Request(Enum):
    """ Node's service request type. """
    Start = "v0"   
    A1 = "a1"
    S1 = "s1"
    R1 = "r1"
    A2 = "a2"
    S2 = "s2"
    R2 = "r2"
    def __str__(self) -> str:
         return self.value     
    def __eq__(self, other):
        return self.value == other.value
    def __hash__(self):
        return hash(self.value)
    
@dataclass(frozen=True)
class Node:
    row  : int
    col  : int
    """ slot, distance from a1 """
    type : Request    
    id   : int | None = None
    """ extra information """
    def name(self) -> str:
        """ ret = 'a' | 'r' | 's' | 'v' """
        return self.type.value[0]
    def head(self) -> int:
        """ ret = 0 | 1 | 2 """
        return int(self.type.value[-1])
    def __repr__(self):
        return f"{self.type}_{self.col}"
    def __eq__(self, other):
        if isinstance(other, Node):
            return self.col == other.col \
               and self.row == other.row \
               and self.type == other.type    
               # self.id == other.id is not tested            
        return False
       
def gams_name(node : Node) -> str:
    name = node.type.value.replace("^","")
    return f"{name}_{node.row}_{node.col}"

def string_to_request(s : str) -> Request:
    for req in list(Request):
        if s == str(req):
            return req
    raise Exception("no match")

def gams_node(name : str) -> Node:
    x = name.split("_")
    req = string_to_request(x[0])
    row = int(x[1])
    col = int(x[2])
    return Node(row, col, req)

@dataclass(frozen=True)
class Arc:
    x : Node
    y : Node
    distance : int
    def __repr__(self):
        gx = gams_name(self.x)
        gy = gams_name(self.y)
        return f"{gx} -> {gy} = cost({self.distance})"
    def __eq__(self, other):
        if isinstance(other, Arc):
            return self.x == other.x and self.y == other.y    
        return False
    
# type aliases
ArcDRPP = Arc
ArcSTSP = Arc
Walk = list[Arc]
type IntMatrix = list[list[int]]

class RowTravel(Enum):
    Skip = 0
    StoN = 1
    NtoS = 2
    StoS = 3
    NtoN = 4
    Patch = 5    
    Balanced = 6
    def __eq__(self, other):
        return self.value == other.value
    def __hash__(self):
        return hash(self.value)

type BalanceSet = int | Literal["*"] 
""" int or "*" """          

@dataclass(frozen=True)
class RowTransition:
    b1 : BalanceSet
    b2 : BalanceSet
    row_travel : RowTravel
    visits : int
    d : int = 0
    cost : int = 0
    
    def __str__(self): 
        if self.row_travel == RowTravel.Balanced:
            return f"$[{self.b1},{self.b2}]^{self.d}$"
        else:
            return f"$({self.b1},{self.b2})^{self.d}$"
    
    def __repr__(self): 
        return self.__str__()
        
    def __eq__(self, other) -> bool:
        if not isinstance(other, RowTransition):
            return False
        return self.b1 == other.b1 and self.b2 == other.b2 \
               and self.row_travel == other.row_travel  
    
class RowTransitions:
    @staticmethod
    def StoN(k : int = 1) -> RowTransition: # row_tr1
        """ (k,-k), default k = 1 """
        assert k >= 1
        return RowTransition(k,-k, RowTravel.StoN, k)
    
    @staticmethod
    def NtoS(k : int = 1) -> RowTransition: # row_tr2
        """ (-k,k) default k = 1 """
        assert k >= 1
        return RowTransition(-k,k, RowTravel.NtoS, k)
    
    @staticmethod
    def NtoN() -> RowTransition: # row_tr3
        """ (0,*) """
        return RowTransition(0,"*", RowTravel.NtoN, 1)
    
    @staticmethod
    def StoS() -> RowTransition: # row_tr4
        """ (*,0) """
        return RowTransition("*",0, RowTravel.StoS, 1)
    
    @staticmethod
    def Patch() -> RowTransition: # row_tr5
        """ (0,0) no patching two tours """
        return RowTransition(0,0, RowTravel.Patch, 2)
    
    @staticmethod
    def Balanced() -> RowTransition: # row_tr6
        """ [0,0] balanced """
        # Balanced transition requires 2 visits, from a1 to a2 and later back
        return RowTransition(0,0, RowTravel.Balanced, 2)
    
    @staticmethod
    def Skip() -> RowTransition:
        """ (\u2217,\u2217) """
        return RowTransition("*","*", RowTravel.Skip, 0)
    
    @staticmethod
    def all_transitions(visits :int) -> list[RowTransition]:
        assert visits >= 1
        ret = []
        ret.append(RowTransitions.NtoN())
        ret.append(RowTransitions.StoS())
        ret.append(RowTransitions.Patch())
        ret.append(RowTransitions.Balanced())
        for k in range(1,visits+1):
            ret.append( RowTransitions.StoN(k) )
            ret.append( RowTransitions.NtoS(k) )        
        return ret  

     

@dataclass(frozen=True)  
class DrppRow: # DRPP_Digraph
    """ Digraph D = (nodes, arcs, cols) """
    nodes : list[Node]  
    """ The list of nodes in the row, always in order from a1 to a2 """  
    arcs : list[ArcDRPP]   
    cols : int            

    def row(self) -> int:
        return self.nodes[0].row
    
    def a1(self) -> Node: return self.nodes[0]
    
    def a2(self) -> Node: return self.nodes[-1]
    
    def is_a1_required(self) -> bool:
        return any(n.head() == 1 for n in self.nodes[1:-1])
    
    def is_a2_required(self) -> bool:
        return any(n.head() == 2 for n in self.nodes[1:-1]) 
    
    def is_empty(self) -> bool:
        return len(self.nodes) == 2  # only a1 and a2 node
    
    def required_nodes(self) -> list[Node]:
        """ delete a1 and a2 nodes """
        return [ n for n in self.nodes[1:-1] ]

    @property
    def a1_col(self) -> int:
        return self.a1().col

    @property
    def a2_col(self) -> int:
        return self.a2().col
    
def create_drpp_row(nodes : list[Node], cols : int) -> DrppRow:
    arcs : list[ArcDRPP] = []
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            d1 = calc_drpp_distance( nodes[i], nodes[j] )
            d2 = calc_drpp_distance( nodes[j], nodes[i] )
            arcs.append( ArcDRPP(nodes[i],nodes[j], d1) )
            arcs.append( ArcDRPP(nodes[j],nodes[i], d2) )
    return DrppRow(nodes, arcs, cols)    
    
@dataclass(frozen=True)  
class SteinerRow: # STSP_Digraph
    """ Steiner TSP problem: Digraph D = (nodes, arcs, cols) """
    nodes : list[Node]
    arcs : list[ArcSTSP]
    cols : int
    """ the number of slots in a row """

@dataclass(frozen=True) 
class Route:
    """ An Eulerian path or tour, no self-loops """
    arcs : list[ArcDRPP]
    cost : int
    time : float = 0.0

    def is_route_balanced(self) -> bool:
        nodes = []
        for arc in self.arcs:
            nodes.append(gams_name(arc.x))
            nodes.append(gams_name(arc.y))
        all_different_nodes = list(set(nodes))
        arcs = [ (gams_name(arc.x), gams_name(arc.y)) for arc in self.arcs ]
        for i in all_different_nodes:
            leaving_count = sum([1 for ii,_ in arcs if ii == i])
            entering_count = sum([1 for _,jj in arcs if jj == i])
            balance = entering_count - leaving_count
            if balance != 0:
                return False
        return True    
    
    def is_eulerian(self) -> bool:
        """ Does this always work? """
        D = nx.MultiDiGraph()
        for a in self.arcs: 
            D.add_edge(gams_name(a.x), gams_name(a.y))
        return nx.is_eulerian(D) 

    def __eq__(self, other) -> bool:
        if not isinstance(other, Route):
            return False
        if self.cost != other.cost:
            return False
        if len(self.arcs) != len(other.arcs):
            return False
        # Compare arcs as sets (unordered), 
        # since order may not matter for a route
        return set(self.arcs) == set(other.arcs)
    
    def __hash__(self):
        # Hash based on cost and the set of arcs (unordered)
        return hash((round(self.cost), frozenset(self.arcs)))

    def has_the_same_arcs(self, other) -> bool:
        assert isinstance(other, Route)
        if len(self.arcs) != len(other.arcs):
            return False
        arcs1 = sorted(self.arcs, key=lambda arc: (arc.x.col, arc.y.col))
        arcs2 = sorted(other.arcs, key=lambda arc: (arc.x.col, arc.y.col))
        for a1, a2 in zip(arcs1, arcs2):
            if a1 != a2:
                return False
        return True

type SingleRowFunc = Callable[[DrppRow, RowTransition], Route]

def all_the_same_head(nodes:list[Node], start:Node):
    """
    only one connected components, 
    for example: (r1,r1,s1,r1) or (r2,r2,s2,s2)
    """
    for node in nodes:
        if node.name() == 'a':
            pass
        elif start.head() != node.head():
            return False
    return True
    
@dataclass(frozen=True)  
class SingleRowProblem:
    nodes : list[Node]
    start : Node
    end : Node
    transition : RowTransition    

def create_problem(row : DrppRow, tr : RowTransition) -> SingleRowProblem:
    match tr.row_travel:
        case RowTravel.StoN:
            return SingleRowProblem(row.nodes, row.a2(), row.a1(), tr)
        case RowTravel.NtoS:
            return SingleRowProblem(row.nodes, row.a1(), row.a2(), tr)
        case RowTravel.StoS:
            return SingleRowProblem(row.nodes, row.a2(), row.a2(), tr)
        case RowTravel.NtoN:
            return SingleRowProblem(row.nodes, row.a1(), row.a1(), tr)
        case RowTravel.Patch:
            # start and end do not matter?
            return SingleRowProblem(row.nodes, row.a1(), row.a2(), tr)
        case RowTravel.Balanced:
            # start and end do not matter?
            return SingleRowProblem(row.nodes, row.a1(), row.a2(), tr)
        case _: raise NotImplementedError(f"{tr}")

def calc_drpp_distance(x : Node, y : Node) -> int:
    assert x.row == y.row, f"{x.row} != {y.row}"
    return abs( x.col - y.col )

def calc_stsp_distance_arc(arc : ArcDRPP, cols : int = 9) -> int:
    """ recursive, see [VR09] equation (1) page 11 """
    x,y = arc.x, arc.y
    a1 = Node(x.row, 0, Request.A1)
    a2 = Node(x.row, cols + 1, Request.A2)
    arc_drpp = lambda x,y: Arc(x,y, calc_drpp_distance(x,y))
    
    if x.type == Request.R1 and y.type != Request.A1:
        return calc_stsp_distance_arc(arc_drpp(x, a1), cols) + \
               calc_stsp_distance_arc(arc_drpp(a1, y), cols)
    
    elif x.type == Request.R2 and y.type != Request.A2:
        return calc_stsp_distance_arc(arc_drpp(x, a2), cols) + \
               calc_stsp_distance_arc(arc_drpp(a2, y), cols)
    
    elif x.type != Request.A1 and y.type == Request.S1:
        return calc_stsp_distance_arc(arc_drpp(x, a1), cols) + \
               calc_stsp_distance_arc(arc_drpp(a1, y), cols)
    
    elif x.type != Request.A2 and y.type == Request.S2:
        return calc_stsp_distance_arc(arc_drpp(x, a2), cols) + \
               calc_stsp_distance_arc(arc_drpp(a2, y), cols)
    else:
        return arc.distance  

def calc_stsp_distance(x : Node, y : Node, cols : int) -> int:
    #assert isinstance(x, Node), f"Expected Node, got {type(x)}"
    #assert isinstance(y, Node), f"Expected Node, got {type(y)}"
    drpp_arc = Arc(x, y, calc_drpp_distance(x,y))
    return calc_stsp_distance_arc(drpp_arc, cols)

def delete_self_loops(arcs : list[Arc]) -> list[Arc]:
    return list( filter(lambda arc : arc.x != arc.y, arcs))

def walk_distance(arcs : Walk):
    return sum( [a.distance for a in arcs] ) 

def only_one_head(nodes : list[Node]) -> Node:
    req = nodes[1:-1]
    if all( n.head() == 1 for n in req ): return nodes[0]
    if all( n.head() == 2 for n in req ): return nodes[-1]
    return nodes[0] # doesn't matter which one

def get_start(nodes : list[Node], tr : RowTransition) -> Node:
    assert type(tr) == RowTransition, \
        f"Expected RowTransition, got {type(tr)}"
    assert type(tr.row_travel) == RowTravel, \
        f"Expected RowTravel, got {type(tr.row_travel)}"
    match tr.row_travel:
        case RowTravel.StoN: return nodes[-1] # the last index
        case RowTravel.NtoS: return nodes[0]
        case RowTravel.NtoN: return nodes[0]
        case RowTravel.StoS: return nodes[-1]
        case RowTravel.Patch: return only_one_head(nodes)
        case RowTravel.Balanced: return only_one_head(nodes)
        case _ : raise Exception(tr.row_travel)

def get_end(nodes : list[Node], tr : RowTransition) -> Node:
    match tr.row_travel:
        case RowTravel.StoN: return nodes[0]
        case RowTravel.NtoS: return nodes[-1]
        case RowTravel.NtoN: return nodes[0]
        case RowTravel.StoS: return nodes[-1]
        case RowTravel.Patch: return only_one_head(nodes)
        case RowTravel.Balanced: return only_one_head(nodes)
        case _ : raise Exception(tr.row_travel)

def get_required_arcs(nodes : list[Node]) -> list[Arc]:
    a1 = nodes[0]
    a2 = nodes[-1] # the last index
    assert a1.type == Request.A1
    assert a2.type == Request.A2

    ret : list[Arc] = []
    for n in nodes[1:-1]:
        if   n.type == Request.R1: 
            ret.append( Arc(n,a1,calc_drpp_distance(n,a1)) )                    
        elif n.type == Request.R2: 
            ret.append( Arc(n,a2,calc_drpp_distance(n,a2)) )             
        elif n.type == Request.S1: 
            ret.append( Arc(a1,n,calc_drpp_distance(a1,n)) )
        elif n.type == Request.S2: 
            ret.append( Arc(a2,n,calc_drpp_distance(a2,n)) )                      
        else:
            raise Exception()
    return ret         

def number_connected_components(arcs : list[Arc]) -> int:
    G = nx.Graph()
    for arc in arcs: G.add_edge( arc.x.col, arc.y.col )
    return nx.number_connected_components(G)

def number_connected_components_fast(arcs: list[Arc]) -> int:
    """Union-Find with path compression + union by size.
    Much faster than building a networkx.Graph for single-row inputs.
    parent[v] < 0  => v is a root, size = -parent[v]
    parent[v] >= 0 => v's parent is column parent[v]
    """
    if not arcs:
        return 0

    parent: dict[int, int] = {}

    def find(x: int) -> int:
        root = x
        while parent[root] >= 0:
            root = parent[root]
        # path compression (two-pass, iterative)
        while x != root:
            parent[x], x = root, parent[x]
        return root

    for arc in arcs:
        x, y = arc.x.col, arc.y.col
        if x not in parent:
            parent[x] = -1
        if y not in parent:
            parent[y] = -1
        rx, ry = find(x), find(y)
        if rx != ry:
            if parent[rx] > parent[ry]:   # rx smaller ⇒ swap
                rx, ry = ry, rx
            parent[rx] += parent[ry]
            parent[ry] = rx

    return sum(1 for v in parent.values() if v < 0)   

def is_a1(node : Node) -> bool:
    return node.type == Request.A1 or \
            node.type == Request.S1 or \
            node.type == Request.R1

def is_a2(node : Node) -> bool:
    return node.type == Request.A2 or \
            node.type == Request.S2 or \
            node.type == Request.R2    

def split_components(arcs : list[Arc]) -> tuple[list[Arc],list[Arc]]:
    comp_a1 : list[Arc] = []
    comp_a2 : list[Arc] = []
    for arc in arcs:
        if is_a1(arc.x) and is_a1(arc.y):   
            comp_a1.append(arc)
        elif is_a2(arc.x) and is_a2(arc.y): 
            comp_a2.append(arc)
        else: raise Exception("invalid arc ", arc)
    return (comp_a1, comp_a2)

def patch_two_subtours(comp1 : list[Arc], 
                       comp2 : list[Arc], 
                       required_arcs : list[Arc]) -> list[Arc]:
    assert len(comp1) > 0 or len(comp2) > 0, \
           "a1 count == 0 && a2 count == 0"
    if len(comp1) == 0: return comp2
    if len(comp2) == 0: return comp1

    minCost = sys.maxsize
    i,j = 0,0
    iMin, jMin = 0,0
    wzMin : Arc | None = None
    yxMin : Arc | None = None

    func_ = lambda arc : not arc in required_arcs
    non_req_arcs1 = list( filter(func_, comp1) )
    non_req_arcs2 = list( filter(func_, comp2) )

    assert len(non_req_arcs1) > 0 or len(non_req_arcs2) > 0, \
        "a1 count == 0 && a2 count == 0"
    if len(non_req_arcs1) == 0: 
        non_req_arcs2 += required_arcs
        return non_req_arcs2
    if len(non_req_arcs2) == 0: 
        non_req_arcs1 += required_arcs
        return non_req_arcs1    

    for wx in non_req_arcs1:
        j = 0
        for yz in non_req_arcs2:
            w,x  = wx.x, wx.y
            y,z  = yz.x, yz.y
            wz = Arc(w,z, calc_drpp_distance(w,z))
            yx = Arc(y,x, calc_drpp_distance(y,x))
            cost = wz.distance + yx.distance - wx.distance - yz.distance
            if cost < minCost:
                minCost = cost
                iMin, jMin = i,j
                wzMin, yxMin = wz, yx
            j = j + 1
        i = i + 1

    ret1 = non_req_arcs1.copy()
    ret2 = non_req_arcs2.copy()
    ret1.pop(iMin)
    ret2.pop(jMin)

    one_component : list[Arc] = []
    for r in ret1: one_component.append(r)
    for r in ret2: one_component.append(r)
    assert wzMin is not None and yxMin is not None
    one_component.append(wzMin)
    one_component.append(yxMin)

    one_component += required_arcs

    return one_component

def undo_steiner(arc : ArcSTSP, cols : int) -> list[ArcDRPP]:
    """ 
    Undo a Steiner arc into a sequence of DRPP arcs. 
    Recursive implementation. 
    cols : int was 9
    """
    a1 = Node(arc.x.row, 0, Request.A1)
    a2 = Node(arc.x.row, cols + 1, Request.A2)
    arc_ = lambda x, y: Arc(x,y, calc_drpp_distance(x,y))    
    if arc.x.type == Request.R1 and arc.y.type != Request.A1:
        return undo_steiner(arc_(arc.x, a1), cols) + \
               undo_steiner(arc_(a1, arc.y), cols)
    if arc.x.type == Request.R2 and arc.y.type != Request.A2:
        return undo_steiner(arc_(arc.x, a2), cols) + \
               undo_steiner(arc_(a2, arc.y), cols)
    if arc.y.type == Request.S1 and arc.x.type != Request.A1:
        return undo_steiner(arc_(arc.x, a1), cols) + \
               undo_steiner(arc_(a1, arc.y), cols)
    if arc.y.type == Request.S2 and arc.x.type != Request.A2:
        return undo_steiner(arc_(arc.x, a2), cols) + \
               undo_steiner(arc_(a2, arc.y), cols)
    return [arc]

def undo_steiner_table_nodes(x : Node, y: Node, cols : int = 10) -> Walk:
    """ table format, see undo_steiner """
    assert x.row == y.row
    a1 = Node(x.row, 0, Request.A1)
    a2 = Node(x.row, cols, Request.A2)
    w = lambda x,y : Arc(x,y, calc_drpp_distance(x,y))
    if x.type == Request.A1:
        if y.type == Request.A1: return [w(x,y)]
        if y.type == Request.R1: return [w(x,y)]
        if y.type == Request.S1: return [w(x,y)]
        if y.type == Request.R2: return [w(x,y)]
        if y.type == Request.S2: return [w(a1,a2), w(a2,y)]
        if y.type == Request.A2: return [w(x,y)]
    if x.type == Request.R1:
        if y.type == Request.A1: return [w(x,y)]
        if y.type == Request.R1: return [w(x,a1), w(a1,y)]
        if y.type == Request.S1: return [w(x,a1), w(a1,y)]
        if y.type == Request.R2: return [w(x,a1), w(a1,y)]
        if y.type == Request.S2: return [w(x,a1), w(a1,a2), w(a2,y)]
        if y.type == Request.A2: return [w(x,a1), w(a1,y)]
    if x.type == Request.S1:
        if y.type == Request.A1: return [w(x,y)]
        if y.type == Request.R1: return [w(x,y)]
        if y.type == Request.S1: return [w(x,a1), w(a1,y)]
        if y.type == Request.R2: return [w(x,y)]
        if y.type == Request.S2: return [w(x,a2), w(a2,y)]
        if y.type == Request.A2: return [w(x,y)]        
    if x.type == Request.R2:
        if y.type == Request.A1: return [w(x,a2), w(a2,y)]
        if y.type == Request.R1: return [w(x,a2), w(a2,y)]
        if y.type == Request.S1: return [w(x,a2), w(a2,a1), w(a1,y)]
        if y.type == Request.R2: return [w(x,a2), w(a2,y)]
        if y.type == Request.S2: return [w(x,a2), w(a2,y)]
        if y.type == Request.A2: return [w(x,y)]     
    if x.type == Request.S2:
        if y.type == Request.A1: return [w(x,y)]
        if y.type == Request.R1: return [w(x,y)]
        if y.type == Request.S1: return [w(x,a1), w(a1,y)]
        if y.type == Request.R2: return [w(x,y)]
        if y.type == Request.S2: return [w(x,a2), w(a2,y)]
        if y.type == Request.A2: return [w(x,y)]       
    if x.type == Request.A2:
        if y.type == Request.A1: return [w(x,y)]
        if y.type == Request.R1: return [w(x,y)]
        if y.type == Request.S1: return [w(x,a1), w(a1,y)]
        if y.type == Request.R2: return [w(x,y)]
        if y.type == Request.S2: return [w(x,y)]
        if y.type == Request.A2: return [w(x,y)]               
    raise NotImplementedError()

def is_single_loop(arcs : list[Arc]) -> bool:
    fst = arcs[0].x.head()
    # do not test the first again, therefore arcs[1:]
    return all( a.x.head() == fst and 
                a.y.head() == fst for a in arcs[1:] )

def solve_empty_row(drpp_row : DrppRow, 
                    transition : RowTransition) -> Route:
    assert drpp_row.is_empty()
    a1 = drpp_row.a1()
    a2 = drpp_row.a2()
    dist = drpp_row.cols + 1
    a1_to_a2 = Arc(a1,a2, dist)
    a2_to_a1 = Arc(a2,a1, dist)    
    k = transition.visits
    if transition == RowTransitions.NtoS(k):
        return Route([a1_to_a2 for _ in range(k)], k * dist)
    elif transition == RowTransitions.StoN(k):
        return Route([a2_to_a1 for _ in range(k)], k * dist)        
    elif transition ==  RowTransitions.NtoN():
        return Route([], 0)
    elif transition ==  RowTransitions.StoS():
        return Route([], 0)    
    elif transition ==  RowTransitions.Patch():
        return Route([], 0)            
    elif transition ==  RowTransitions.Skip():
        return Route([], 0)                    
    elif transition ==  RowTransitions.Balanced():
        return Route([a1_to_a2, a2_to_a1], 2*dist)
    else:
        raise NotImplementedError(transition)

def is_a1_node(node : Node)-> bool:
    return node.type == Request.A1 or \
            node.type == Request.S1 or \
            node.type == Request.R1

def is_a2_node(node : Node)-> bool:
    return node.type == Request.A2 or \
            node.type == Request.S2 or \
            node.type == Request.R2

def split_drpp_row(drpp_row : DrppRow) -> tuple[DrppRow, DrppRow]:
    a1_nodes = [n for n in drpp_row.nodes if is_a1_node(n)] + [drpp_row.a2()]
    a2_nodes = [drpp_row.a1()] + [n for n in drpp_row.nodes if is_a2_node(n)]

    drpp_a1 = create_drpp_row(a1_nodes, drpp_row.cols)
    drpp_a2 = create_drpp_row(a2_nodes, drpp_row.cols)

    return drpp_a1, drpp_a2

def solve_no_patch(drpp_row : DrppRow, 
                   sol_func :Callable[[DrppRow, RowTransition], Route]
                   ) -> Route:
    """ May not be as fast as possible """
    drpp_a1, drpp_a2 = split_drpp_row(drpp_row)

    if drpp_a1.required_nodes() == []:
        sol_a1 = Route([], 0)
    else:
        sol_a1 = sol_func(drpp_a1, RowTransitions.NtoN())

    if drpp_a2.required_nodes() == []:
        sol_a2 = Route([], 0)
    else:
        sol_a2 = sol_func(drpp_a2, RowTransitions.StoS())
    arcs = sol_a1.arcs + sol_a2.arcs
    return Route(arcs, sol_a1.cost + sol_a2.cost)

def solve_balanced(drpp_row : DrppRow, 
                   sol_func :Callable[[DrppRow, RowTransition], Route]
                   ) -> Route:
    nodes = drpp_row.required_nodes()
    if all_the_same_head(nodes, drpp_row.a1()):
        return sol_func(drpp_row, RowTransitions.StoS())
    elif all_the_same_head(nodes, drpp_row.a2()):
        return sol_func(drpp_row, RowTransitions.NtoN())
    else:
        # NtoN or StoS could be chosen here
        return sol_func(drpp_row, RowTransitions.NtoN())  

