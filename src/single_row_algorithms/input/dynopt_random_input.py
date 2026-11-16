# dynopt/dynopt_random_input.py
import random
from single_row_algorithms import DrppProblem, ProblemType
from single_row_algorithms import generate_random_row_10

def random_start(nrows : int) -> tuple[int,str]:
    """ do not change the implementation """
    row = random.randint(1,nrows)
    head = "a1" if random.randint(0,1) else "a2"
    return (row, head)

def gaussian_noise_problem(nrows : int, 
                           start : tuple[int,str] | None = (1,"a1"), 
                           seed = 0,
                           assumptions = ProblemType.START) -> DrppProblem:
    """ easy density, with less nodes, do not change the implementation """
    assert nrows >= 1
    assert start == None or start[0] <= nrows 
    assert start == None or start[1] == "a1" or start[1] == "a2"
    random.seed(seed)
    ret = []
    for i in range(1, nrows+1):
        func = lambda: random.randint(1,4)
        ret.append( generate_random_row_10(i, func) )
        #ret.append( RowGenerator.generate_random_row(i, func) )

    start = random_start(nrows) if start == None else start
                    
    return DrppProblem(ret, nrows, start, assumptions=assumptions)
