""" The single-row optimization package """
from .linear.single_row_algorithm import SingleRowAlgorithm
from .monge.single_row_monge import SingleRowMonge
from .scip.single_row_scip import SingleRowSCIP
from .gg.single_row_gg import SingleRowGG
from .brute_force.single_row_brute_force import SingleRowAlgorithmBF

from .core import (Arc, ArcDRPP, ArcSTSP, DrppRow, 
    SteinerRow, walk_distance, 
    calc_stsp_distance, gams_name, Node,
    calc_drpp_distance,
    Request, Route, RowTransition, solve_empty_row,
    RowTransitions,
    RowTransitions as RT,
    SingleRowProblem, all_the_same_head,
    create_problem, solve_empty_row,
    SingleRowFunc, BalanceSet, RowTravel, undo_steiner,
    get_start, get_end, get_required_arcs, IntMatrix)

# from .core import (RowNode, start_state, finish_state,
#     retrieval_constant, storage_constant, gg_distance, drpp_distance,
#     stsp_distance, drpp_matrix, stsp_matrix, gg_matrix)

from .scip.single_row_scip_scf import ArcCostDict, SteinerATSP

from .input.single_row_generator import (RowGenerator, create_drpp_row)
from .input.single_row_random_input import (generate_random_row_seed, 
                                            generate_random_row_10)
from .linear.single_row_algorithm import (convert_to_steiner_row, 
    undo_steiner_graph, cost_matrix_drpp, 
    cost_matrix_stsp_no_diagonals)

from drawsvg import Drawing
from .plotting.draw_single_row import plot_single_row_solution
from .plotting.draw_single_row import plot_single_row_solution2
from .plotting.draw_single_row import plot_single_row_problem
# from .plotting.single_row_print import pretty_print_route

from .gg.gg64_tsp import Job, create_gilmore_gomory_matrix_from_jobs
from .gg.gg64_tsp import step_T1_to_T4_slow
from .gg.gg64_tsp import step_P1, step_P2, step_P3, step_T1_to_T4_slow
from .gg.gg64_tsp import total_cost

# from .gg.gg_tools import is_monge_matrix, create_Monge_matrix, is_permuted_Monge_matrix
# from .gg.gg_tools import is_permuted_Monge_matrix_brute_force
# from .gg.gg_tools import create_Gilmore_Gomory_matrix
# from .gg.single_row_gg import create_gg_matrix_stsp, create_jobs_from_drpp_row

# from .gg.kabadi02_tsp import GG_Data, solve_gilmore_gomory_tsp, create_patching_multigraph
# from .gg.kabadi02_tsp import create_density_matrix
# from .gg.kabadi02_tsp import extract_beta_nodes, multiply_betas

# from .gg.single_row_gg_kabadi import SingleRowKabadi

# from .gg.gg_data import plot_patching_graph


from .input.dynopt_base import DrppProblem, ProblemType
from .input.dynopt_converter import Converter
from .input.dynopt_base import TourProblem
from .input.tour_generator import TourGenerator



class SingleRowAlgorithms:
    """ A class that provides static methods for solving
    single-row optimization problems using various algorithms. """

    @staticmethod
    def OptimalTour(drpp_row : DrppRow, transition : RowTransition) -> Route:
        return SingleRowAlgorithm.OptimalTour(drpp_row, transition)

    @staticmethod
    def OptimalTourMonge(drpp_row : DrppRow, transition : RowTransition) -> Route:
        return SingleRowMonge.OptimalTourMonge(drpp_row, transition)
    
    @staticmethod
    def OptimalTourDRPP(drpp_row : DrppRow, transition : RowTransition) -> Route:
        return SingleRowSCIP.OptimalTourDRPP(drpp_row, transition)

    @staticmethod
    def OptimalTourSteinerSCF(drpp_row : DrppRow, transition : RowTransition) -> Route:
        return SingleRowSCIP.OptimalTourSteinerSCF(drpp_row, transition)
    
    @staticmethod
    def OptimalTourBF(drpp_row : DrppRow, transition : RowTransition) -> Route:
        return SingleRowAlgorithmBF.OptimalTourBF(drpp_row, transition)

    @staticmethod
    def OptimalTourGG(drpp_row : DrppRow, transition : RowTransition) -> Route:
        return SingleRowGG.OptimalTourGG(drpp_row, transition)

    # @staticmethod
    # def OptimalTourKabadi(drpp_row : DrppRow, transition : RowTransition) -> Route:
    #     return SingleRowKabadi.OptimalTourKabadi(drpp_row, transition)

__all__ = [
    "SingleRowAlgorithm",
    "SingleRowMonge",
    "SingleRowSCIP",
    "SingleRowAlgorithmBF",
    "SingleRowGG",
    "Arc", "ArcDRPP", "ArcSTSP", "DrppRow",
    "SteinerRow", "walk_distance", "calc_stsp_distance", "gams_name", "Node",
    "SingleRowFunc", "BalanceSet", "RowTravel",
    "Request", "Route", "RowTransition", "solve_empty_row",
    "RowTransitions",
    "SingleRowProblem", "all_the_same_head",
    "create_problem", "create_drpp_row",
    "convert_to_steiner_row", "undo_steiner_graph", "undo_steiner", 
    "cost_matrix_drpp", "cost_matrix_stsp_no_diagonals", 
    "get_start", "get_end", "get_required_arcs",
    "Drawing", 
    #"plot_single_row_solution", "plot_single_row_solution2", 
    #"plot_single_row_problem", "pretty_print_route"
]