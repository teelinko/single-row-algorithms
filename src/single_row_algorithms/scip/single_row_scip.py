# single_row_scip.py
import sys
sys.path.append("..")
sys.path.append("../scip")

from ..core import (DrppRow, Route, RowTransition,
                    create_problem, solve_empty_row)

from .single_row_scip_drpp import solve_Christofides_DRPP_model
from .single_row_scip_scf import solve_steiner_SCF_model

class SingleRowSCIP:
    @staticmethod
    def OptimalTourSteinerSCF(drpp_row : DrppRow, 
                              transition : RowTransition) -> Route:
        """ works (not balanced is implemented) """
        if drpp_row.is_empty():
            return solve_empty_row(drpp_row, transition)
        else:             
            problem = create_problem(drpp_row, transition)
            return solve_steiner_SCF_model(drpp_row, problem)

    @staticmethod
    def OptimalTourDRPP(drpp_row : DrppRow, 
                        transition : RowTransition) -> Route:
        """ Christofides DRPP implementation, works """
        if drpp_row.is_empty():
            return solve_empty_row(drpp_row, transition)
        else:        
            problem = create_problem(drpp_row, transition)
            return solve_Christofides_DRPP_model(problem, drpp_row)

