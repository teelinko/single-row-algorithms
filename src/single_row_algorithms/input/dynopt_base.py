from dataclasses import dataclass
import math
from enum import Enum

from single_row_algorithms import DrppRow
from single_row_algorithms import (Node, Request, 
                                        RowTransition,
                                        RowTransitions as RT)

class ProblemType(Enum):
    """ problem assumptions """
    BASE  = "BASE"  # original
    START = "START" # fix start and free end
    PATCH = "PATCH" # includes patching, free end
    MULTI = "MULTI" # includes patch, free end

@dataclass(frozen=True)
class DrppProblem:
    """ the multi-row DRPP problem """
    rows : list[DrppRow]
    nrows : int    
    start : tuple[int,str]= (1,"a1")
    assumptions : ProblemType = ProblemType.START
    crossover_cost : int = 1
    depot_cost : int | bool = 0
    bigM : int = 999

    def a1(self, row : int):
        assert 1 <= row and row <= self.nrows
        return self.rows[row-1].a1()
    
    def a2(self, row : int):
        assert 1 <= row and row <= self.nrows
        return self.rows[row-1].a2()    

    def cols(self):
        return self.rows[0].cols

    def start_row(self) -> int: 
        assert self.start[0] >= 1
        return self.start[0]
    
    def start_head(self) -> str: 
        assert self.start[1] == "a1" or self.start[1] == "a2"
        return self.start[1]
    
    def start_node(self) -> Node:
        col = 0          if self.start_head() == "a1" else 10
        req = Request.A1 if self.start_head() == "a1" else Request.A2
        return Node(self.start_row(), col, req)
    
    def all_nodes(self) -> list[Node]:
        ret = []
        for i in self.rows:
            ret.append( i.nodes )
        return sum(ret, []) # flatten

    def number_of_nodes(self):
        sum = 0
        for i in self.rows:
            sum += len(i.nodes)
        return sum
    
    def n_max(self) -> int:
        return int(math.floor( self.nrows / 2 ))

class TourSolution:
    """ mutable tour solution """
    rows : int
    row_transition : list[RowTransition]
    row_cost : list[int]
    crossover_cost : int
    a1_left : list[int]
    a1_right : list[int]
    a2_left : list[int]
    a2_right : list[int]
    start : tuple[int,int] | None = None
    """(row, head)"""
    end : tuple[int,int] | None = None
    """(row, head)"""
    cost : int = 0
    components : int = -1
    eulerian : bool = False
    time : float = 0.0

    def __init__(self, rows : int):
        self.rows = rows
        self.row_transition = [RT.Skip() for _ in range(rows)]
        self.a1_left  = [0 for _ in range(rows)]
        self.a1_right = [0 for _ in range(rows)]
        self.a2_left  = [0 for _ in range(rows)]
        self.a2_right = [0 for _ in range(rows)]

        self.row_cost = [0 for _ in range(rows)]

        self.cols = 10          # a2 col, FIX THIS
        self.crossover_cost = 1 # FIX THIS

        # debugging
        # self._minus : list[list[EC]] = [] 
        # self._plus : list[list[EC]] = [] 
        # self._zero : list[list[EC]] = []        

    def get_start_node(self) -> Node:
        assert self.start != None
        assert 1 <= self.start[0]
        assert self.start[1] == 1 or self.start[1] == 2
        row = self.start[0]
        col = 0          if self.start[1] == 1 else self.cols
        req = Request.A1 if self.start[1] == 1 else Request.A2
        return Node(row, col, req)
    
    def get_end_node(self) -> Node:
        assert self.end != None
        assert 1 <= self.end[0]
        assert self.end[1] == 1 or self.end[1] == 2
        row = self.end[0]
        col = 0          if self.end[1] == 1 else self.cols
        req = Request.A1 if self.end[1] == 1 else Request.A2
        return Node(row, col, req)    
    
    def is_eulerian(self) -> bool:
        raise NotImplementedError()

    def _components(self) -> int:
        raise NotImplementedError()    

type IntMatrix = list[list[int]]

@dataclass(frozen=True)
class TourProblem:
    nrows : int
    matrix : IntMatrix
    start_row : int
    start_head : str
    """ "a1" or "a2" """
    assumptions : ProblemType
    """ problem type """
        
    def dist_matrix(self, row:int, col:int) -> int:
        assert 1 <= row and row <= self.nrows, "row = " +str(row)
        return self.matrix[col][row-1] 
    
    def n_max(self) -> int:
        """ the maximum number of arcs between rows. """
        return math.floor( self.nrows / 2)

    def row_cost(self, row:int, tr:RowTransition) -> int:
        assert 1 <= row and row <= self.nrows
        if tr == RT.StoN(): return self.dist_matrix(row, 0)
        if tr == RT.NtoS(): return self.dist_matrix(row, 1)
        if tr == RT.NtoN(): return self.dist_matrix(row, 2)
        if tr == RT.StoS(): return self.dist_matrix(row, 3)
        if tr == RT.Patch(): return self.dist_matrix(row, 4)
        if tr == RT.Balanced(): return self.dist_matrix(row, 5)
        k = abs(tr.visits)
        if k >= 2:
            if tr == RT.StoN(k): return self.dist_matrix(row, 2*k + 2)
            if tr == RT.NtoS(k): return self.dist_matrix(row, 2*k + 3)
        if tr == RT.Skip(): 
            k = self.n_max()
            val = self.dist_matrix(row, 2*k + 4)
            assert val == 0 or val == 999 # NOTE: FIX THIS
            return val
        raise Exception(f"invalid transition: {tr}")    