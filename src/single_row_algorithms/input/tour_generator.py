""" benchmark file """

from single_row_algorithms import DrppProblem, ProblemType
from .dynopt_random_input import gaussian_noise_problem

class TourGenerator:

    @staticmethod
    def gaussian_noise_problem(nrows : int, 
                               start : tuple[int,str] | None = (1,"a1"), 
                               seed = 0,
                               assumptions = ProblemType.START) -> DrppProblem:
        """ easy density, with less nodes, do not change the implementation """
        return gaussian_noise_problem(nrows, start, seed, assumptions)
    