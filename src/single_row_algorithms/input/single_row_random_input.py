# single_row/single_row_random_input.py
import random
from ..core import DrppRow, Node, Request, create_drpp_row
from typing import Callable

def generate_random_row_no_seed(row:int, 
                                num_jobs : int, 
                                row_size : int) -> DrppRow:
    """ 
    Do not change the implementation! 
    random.seed(int) must be called prior to calling this function
    """
    assert 1 <= row_size
    assert 1 <= num_jobs and num_jobs < row_size
    
    nodes : list[Node] = []    
    req : list[Request] = [Request.R1, Request.S1, Request.R2, Request.S2]
    cols : list[int] = list(range(1, row_size))

    a1 = Node(row, 0, Request.A1)
    nodes.append(a1)

    for _ in range(num_jobs):
        col = random.choice(cols)
        type_ = random.choice(req)
        cols.remove(col)
        x = Node(row, col, type_)
        nodes.append(x)

    a2 = Node(row, row_size, Request.A2) 
    nodes.append(a2)
    nodes.sort(key=lambda x: x.col) #this must be sorted
    return create_drpp_row(nodes, row_size - 1) 

# NOTE: generate_random_row_10 and generate_random_row_seed
# produce different outputs

def generate_random_row_10(row:int, 
                           random_func : Callable[[], int]) -> DrppRow:
    """ 
    do not change the implementation! \n
    random.seed(int) must be called prior to calling this function
    """
    num_jobs = random_func()
    assert 1 <= num_jobs and num_jobs < 10
    return generate_random_row_no_seed(row, num_jobs, 10)

def generate_random_row_seed(row:int, 
                             num_jobs : int, 
                             row_size : int, 
                             seed = 0) -> DrppRow:
    """ The container row is larger.
        Do not change the implementation! """
    random.seed(seed)
    # num_jobs = random_func()
    return generate_random_row_no_seed(row, num_jobs, row_size)
