# gg64_tsp.py
from typing import Any, Callable
from sympy import Matrix, zeros, integrate, Symbol
from sympy.combinatorics.permutations import Permutation
from dataclasses import dataclass
from networkx import Graph, connected_components

@dataclass(frozen=True)
class Job:
    """ Job with a node """
    i : int
    """ index >= 0, 0-based indexing"""
    a :int
    """ start state """
    b :int
    """ end/completion state """
    node : Any | None = None
    """ the node associated with the job """

@dataclass(frozen=True)
class Beta:
    """ transposition <i,i+1>, 0-based indexing """
    i : int
    value : int    

def step_P1(table : list[Job]) -> list[Job]:
    """ index the jobs by end state b, 0-based indexing """
    jobs = sorted(table, key = lambda job : job.b)
    return [Job(i, jobs[i].a, jobs[i].b, jobs[i].node ) for i in range(len(table))]

def step_P2(table0 : list[Job]) -> list[Job]:
    """ sort the jobs by start state a """
    return sorted(table0, key = lambda job: job.a)

def step_P3(table0 : list[Job]) -> Permutation:
    """ Find a permutation phi """
    return Permutation( [job.i for job in table0] )

def B_i(table0 : list[Job], i : int) -> int:
    return table0[i].b

def A_phi_i(table0, phi : Permutation, i : int) -> int: 
    return table0[phi.array_form[i]].a

def max_B_A_phi(table0, phi, i) -> int:
    return max( B_i(table0,i), A_phi_i(table0, phi, i) )

def min_B_A_phi(table0, phi, i) -> int:
    return min( B_i(table0,i), A_phi_i(table0, phi, i) )

def calculate_beta(table0 : list[Job], 
                   phi : Permutation, 
                   i : int,
                   integrate_func : Callable) -> Beta:
    """ Compute c_phi( beta_{i} )"""
    assert 0 <= i < len(table0)
    lb = max_B_A_phi(table0, phi, i) 
    ub = min_B_A_phi(table0, phi, i+1)
    if lb < ub:
        return Beta(i, int(integrate_func(lb,ub)))
    else:
        return Beta(i, 0)

def step_P4(table0 : list[Job], 
            phi : Permutation, 
            calc_beta : Callable,
            int_func : Callable) -> list[Beta]:
    """ calculate betas(i) = (i,i+1) from 1 to N -1 and sort them"""
    n = len(table0)
    betas = [calc_beta(table0, phi, i, int_func) for i in range(0,n-1)]
    return sorted(betas, key=lambda x : x.value)

def step_S1(phi : Permutation) -> Graph:
    """Create a patching graph G = (N,E) """
    n = len(phi.array_form)
    graph = Graph()
    for i in range(0,n): # G has N nodes
        graph.add_node(i)
    list_a = list(range(0,n))
    list_b = phi.array_form
    for i in range(0,n):
        ii = list_a[i]
        jj = list_b[i]
        if ii != jj: # not a loop
            graph.add_edge(ii,jj)
    return graph

def get_component(components, value) -> int:
    for i, comp in enumerate(components):
        if value in comp:
            return i
    raise Exception(f"{value} is not in any component")

def select_the_smallest_beta(sorted_betas, components) -> Beta:
    """ select the smallest beta such that i and i+1 
        are in different components """
    for beta in sorted_betas:
        i_index = get_component(components, beta.i)
        i_plus_1_index = get_component(components, beta.i + 1)
        # i and i+1 are in different components
        if i_index != i_plus_1_index:
            return beta    
    raise Exception("should not be here") 

def step_S1_to_S3_slow(phi : Permutation, 
                  betas : list[Beta]) -> list[tuple[int,int]]:
    """ Select the set of arcs by
        finding the minimal cost spanning tree """
    graph = step_S1(phi)    

    _betas = betas.copy()
    R_edges : list[tuple[int,int]] = []
    
    while True:
        components = list(connected_components(graph))
        if len(components) == 1:
            return R_edges # goto step T1
        elif len(components) >= 2:
            b = select_the_smallest_beta(_betas, components)
            _betas.remove(b)
            R_edge = (b.i, b.i+1)
            R_edges.append( R_edge )
            graph.add_edge( R_edge[0], R_edge[1] )

def step_S1_to_S3_fast(phi: Permutation, 
                  betas: list[Beta]) -> list[tuple[int, int]]:
    n = len(phi.array_form)

    # --- Disjoint Set Union (DSU) with path compression + union by rank ---
    parent = list(range(n))
    rank   = [0] * n

    def find(x: int) -> int:
        root = x
        while parent[root] != root:
            root = parent[root]
        # path compression
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    def union(x: int, y: int) -> bool:
        rx, ry = find(x), find(y)
        if rx == ry:
            return False
        if rank[rx] < rank[ry]:
            rx, ry = ry, rx
        parent[ry] = rx
        if rank[rx] == rank[ry]:
            rank[rx] += 1
        return True

    # 1) Seed the DSU with the 0-weight phi edges (the existing graph G).
    for i in range(n):
        j = phi.array_form[i]
        if i != j:
            union(i, j)

    # 2) Count the initial number of connected components.
    num_components = len({find(i) for i in range(n)})
    if num_components == 1:
        return []                       # goto step T1

    # 3) Kruskal on the sorted beta edges.
    #    `betas` is already sorted by `beta.value` (see step_P4).
    R_edges: list[tuple[int, int]] = []
    for beta in betas:
        if num_components == 1:
            break
        if union(beta.i, beta.i + 1):
            R_edges.append((beta.i, beta.i + 1))
            num_components -= 1

    return R_edges

def step_T1(R_edges : list[tuple[int,int]], 
            jobs0 : list[Job], 
            phi : Permutation) -> tuple[list,list]:
    group1 : list[tuple[int,int]] = []
    group2 : list[tuple[int,int]] = []
    for arc in R_edges:
        i = arc[0]
        if A_phi_i(jobs0, phi, i) >= B_i(jobs0,i):
            group1.append( arc )
        else:
            group2.append( arc )
    return group1, group2

def step_T2(group1 : list[tuple[int,int]]) -> list[int]: 
    """ return the i indexes in decreasing order """
    return sorted( [x[0] for x in group1], reverse=True )

def step_T3(group2 : list[tuple[int,int]]) -> list[int]: 
    """ return the i indexes in increasing order """
    return sorted( [x[0] for x in group2], reverse=False )

def step_T4(phi : Permutation, betas : list[Permutation]) -> Permutation:
    """ psi = (beta5 * (beta4 * (beta2 * (beta3 * phi))) """
    tour = phi
    for beta in betas:
        tour = beta * tour
    assert isinstance(tour, Permutation)
    return tour

def step_T1_to_T4_slow(phi : Permutation, 
                  table : list[Job], 
                  R_edges : list[tuple[int, int]]) -> Permutation:
    """ find the optimal permutation """
    group1, group2 = step_T1(R_edges, table, phi)
    i_indexes = step_T2(group1)
    j_indexes = step_T3(group2)
    pyramidal = i_indexes + j_indexes
    n = len(phi.array_form)
    adj_trans = [ Permutation(k, k+1, size=n) for k in pyramidal]
    tour = step_T4(phi, adj_trans)
    return tour

def step_T1_to_T4_fast(phi, table, R_edges):
    group1, group2 = step_T1(R_edges, table, phi)
    i_indexes = step_T2(group1)          # decreasing
    j_indexes = step_T3(group2)          # increasing
    pyramidal = i_indexes + j_indexes
    n = len(phi.array_form)
    p = list(phi.array_form) # p[i] = phi(i)
    for k in pyramidal:
        # tour_new(i) = tour_old(beta(i))  with beta = (k, k+1)
        # => swap p[k] and p[k+1]
        p[k], p[k + 1] = p[k + 1], p[k]
    return Permutation(p, size=n)

def gg64_solve0(table0 : list[Job], calc_beta : Callable, integrate_func : Callable) -> Permutation:
    """ step_P1(input) has already been applied to get table0 """
    temp0 = step_P2(table0)
    phi = step_P3(temp0)
    components = len(phi.full_cyclic_form)
    if components == 1:
        return phi
    else:
        betas = step_P4(table0, phi, calc_beta, integrate_func)    
        R_edges = step_S1_to_S3_fast(phi, betas)  
        tour0    = step_T1_to_T4_fast(phi, table0, R_edges)
        return tour0
    
def gg64_solve(input : list[Job], calc_beta : Callable, integrate_func : Callable) -> Permutation:
    table0 = step_P1(input)
    return gg64_solve0(table0, calc_beta, integrate_func)

# matrix form should not be used
def total_cost(perm0: Permutation, matrix0: Matrix) -> int:
    """ the total changeover cost, 0-based indexing """
    ret = 0
    for i in range(len(perm0.array_form)):
        ret += matrix0[i, perm0.array_form[i]] # type: ignore
    return ret

# used outside
def create_gilmore_gomory_matrix_from_jobs(jobs : list[Job], f ,g) -> Matrix:
    n = len(jobs)
    matrix = zeros(n,n, dtype=int)
    x = Symbol('x')
    for i in range(n):
        for j in range(n):
            a_j = jobs[j].a
            b_i = jobs[i].b
            if b_i <= a_j:
                matrix[i,j] = integrate(f, (x, b_i, a_j))
            else:
                matrix[i,j] = integrate(g, (x, a_j, b_i))    
    return Matrix(matrix)