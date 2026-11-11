"""
generates row problems
"""
from typing import Callable
from ..core import DrppRow, Node, Request, gams_node, create_drpp_row

from .single_row_random_input import (generate_random_row_seed, 
                                      generate_random_row_10)

class RowGenerator:
    @staticmethod
    def Row1() -> DrppRow:
        nodes = [
            Node(1, 0, Request.A1, 1), 
            Node(1, 1, Request.S1, 2),  
            Node(1, 2, Request.R1, 3), 
            Node(1, 9, Request.S2, 4), 
            Node(1, 10, Request.A2, 5) 
        ]
        return create_drpp_row(nodes, 9)
    
    @staticmethod
    def Row2(row : int = 2) -> DrppRow:
        nodes = [
            Node(row, 0, Request.A1,6), 
            Node(row, 8, Request.S2,7), 
            Node(row, 9, Request.R2,8), 
            Node(row, 10, Request.A2,9), 
        ]
        return create_drpp_row(nodes, 9)
    
    @staticmethod
    def Row3() -> DrppRow:
        nodes = [
            Node(3, 0, Request.A1,10), 
            Node(3, 1, Request.R1,11), 
            Node(3, 2, Request.S2,12), 
            Node(3, 10, Request.A2,13), 
        ]
        return create_drpp_row(nodes, 9)
    
    @staticmethod
    def Row4() -> DrppRow:
        nodes = [
            Node(4, 0, Request.A1,14), 
            Node(4, 6, Request.S1,15), 
            Node(4, 8, Request.R2,16), 
            Node(4, 9, Request.S2,17), 
            Node(4, 10, Request.A2,18), 
        ]
        return create_drpp_row(nodes, 9)

    @staticmethod
    def Row5() -> DrppRow:
        nodes = [
            Node(5, 0, Request.A1,19), 
            Node(5, 1, Request.R1,20), 
            Node(5, 2, Request.S1,21), 
            Node(5, 10, Request.A2,22), 
        ]
        return create_drpp_row(nodes, 9)

    @staticmethod
    def Row6() -> DrppRow:
        nodes = [
            Node(6, 0, Request.A1,23), 
            Node(6, 3, Request.R1,24), 
            Node(6, 5, Request.S1,25), 
            Node(6, 6, Request.S1,26),
            Node(6, 9, Request.R2,27),
            Node(6, 10, Request.A2,28), 
        ]
        return create_drpp_row(nodes, 9)   

    @staticmethod
    def generate_random_row(row:int, random_func : Callable[[], int]) -> DrppRow:
        """ 
        no seed, row_size = 10,
        do not change the implementation! 
        """

        """
        nodes = []    
        req = [Request.R1, Request.S1, Request.R2, Request.S2]
        cols = [1,2,3,4,5,6,7,8,9]

        a1 = Node(row, 0, Request.A1)
        nodes.append(a1)
        
        num_jobs = random_func()

        for _ in range(num_jobs):
            col = random.choice(cols)
            type = random.choice(req)
            cols.remove(col)
            x = Node(row, col, type)
            nodes.append(x)

        a2 = Node(row, 10, Request.A2) 
        nodes.append(a2)
        nodes.sort(key=lambda x: x.col) ### why this must be sorted?
        return create_drpp_row(nodes, 9)
        """

        return generate_random_row_10(row, random_func)
    
    @staticmethod
    def generate_random_row_seed(row:int, num_jobs : int, 
                                 row_size : int, seed = 0) -> DrppRow:
        assert row >= 1
        assert row_size > num_jobs
        assert seed >= 0
        return generate_random_row_seed(row, num_jobs, row_size, seed)    
    
    @staticmethod
    def construct_problem(nodes : list[str]) -> DrppRow:
        """ for example, ['a1_1_0', 'r2_1_1', 's2_1_2', 's1_1_7', 'a2_1_10'] """
        lista = list(map(gams_node, nodes))
        return create_drpp_row(lista, 9)
    
    @staticmethod
    def hard_problem(): 
        """ a hard test problem. """
        return RowGenerator.construct_problem(
            ['a1_1_0', 's2_1_2', 'r2_1_3', 
             's1_1_7', 'r1_1_9', 'a2_1_10'])
    
    @staticmethod
    def empty_row(row : int):
        nodes = [
            Node(row, 0, Request.A1), 
            Node(row, 10, Request.A2), 
        ]
        return create_drpp_row(nodes, 9)
    
