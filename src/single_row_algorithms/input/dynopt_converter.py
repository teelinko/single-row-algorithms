import math
import numpy as np

from .dynopt_base import TourProblem, DrppProblem

from single_row_algorithms import (Route, RowTransition, RowTransitions, SingleRowFunc)

type RouteDict = dict[tuple[int, RowTransition],Route]

class Converter:

    @staticmethod
    def create_cost_dict_dynopt(problem : DrppProblem, 
                                f : SingleRowFunc) -> RouteDict:
        """ higher-order function """
        ret : RouteDict = {}
        for i, drpp_row in enumerate(problem.rows):   
            row = i + 1

            ret[row, RowTransitions.StoN(1)] = f(drpp_row, RowTransitions.StoN(1))
            ret[row, RowTransitions.NtoS(1)] = f(drpp_row, RowTransitions.NtoS(1))
            ret[row, RowTransitions.NtoN()]  = f(drpp_row, RowTransitions.NtoN())
            ret[row, RowTransitions.StoS()]  = f(drpp_row, RowTransitions.StoS())
            ret[row, RowTransitions.Patch()] = f(drpp_row, RowTransitions.Patch())
            ret[row, RowTransitions.Balanced()] = f(drpp_row, RowTransitions.Balanced())
            for k in range(2, problem.n_max() + 1 ):
                ret[row, RowTransitions.StoN(k)] = f(drpp_row, RowTransitions.StoN(k))
                ret[row, RowTransitions.NtoS(k)] = f(drpp_row, RowTransitions.NtoS(k))                  
            ret[row, RowTransitions.Skip()] = Route([], problem.bigM)

            if drpp_row.is_empty():
                ret[row, RowTransitions.Skip()] = Route([], 0)
                ret[row, RowTransitions.NtoN()] = Route([], problem.bigM)
                ret[row, RowTransitions.StoS()] = Route([], problem.bigM)
                ret[row, RowTransitions.Patch()] = Route([], problem.bigM)                      
        return ret    
    
    @staticmethod
    def convert_dict_to_distance_matrix(sols : RouteDict) -> list[list[int]]:
        n = max([k[0] for k in sols.keys()])
        nmax = math.floor( n / 2)
        matrix = []
        for row in range(1,n+1):
            cols = [sols[row,RowTransitions.StoN(1)].cost,
                    sols[row,RowTransitions.NtoS(1)].cost,
                    sols[row,RowTransitions.NtoN()].cost,
                    sols[row,RowTransitions.StoS()].cost,
                    sols[row,RowTransitions.Patch()].cost,
                    sols[row,RowTransitions.Balanced()].cost]        
            
            for k in range(2, nmax + 1):
                cols.append(sols[row, RowTransitions.StoN(k)].cost)
                cols.append(sols[row, RowTransitions.NtoS(k)].cost)

            skip_cost = sols[row, RowTransitions.Skip()].cost
            assert skip_cost == 0 or skip_cost == 999, skip_cost
            cols.append(skip_cost)
            
            matrix.append(cols)

        array = np.array(matrix)
        array = array.transpose()
        return array.tolist()  
    
    @staticmethod
    def convert_drpp_problem_to_tour_problem(problem : DrppProblem, f : SingleRowFunc) -> TourProblem:
        assert type(problem) == DrppProblem
        route_sols = Converter.create_cost_dict_dynopt(problem, f)
        cost_matrix = Converter.convert_dict_to_distance_matrix(route_sols)
        return TourProblem(problem.nrows, 
                        cost_matrix, 
                        problem.start_row(), 
                        problem.start_head(), 
                        problem.assumptions) 
    