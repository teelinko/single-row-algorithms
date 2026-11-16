import networkx as nx
import matplotlib.pyplot as plt
import random
import math
import drawsvg as draw
from drawsvg import Drawing

from ..core import Request, Route, DrppRow, get_required_arcs, Node, Arc

def __subscript(i:int):
    match i:
        case 0: return '\u2080'
        case 1: return '\u2081'
        case 2: return '\u2082'
        case 3: return '\u2083'
        case 4: return '\u2084'
        case 5: return '\u2085'
        case 6: return '\u2086'
        case 7: return '\u2087'
        case 8: return '\u2088'
        case 9: return '\u2089'
        case 10: return '\u2081\u2080'
        case _: raise NotImplementedError()

def __superscript(i:int):
    match i:
        case 0: return '\u2070'
        case 1: return '\u00B9'
        case 2: return '\u00B2'
        case _: raise NotImplementedError()

node_color = "#ffffff"
arrow_color = 'black'

def draw_head1(d:Drawing, x, y, col):
    d.append(draw.Circle(x, y, 6, fill=node_color, stroke_width=1, stroke='black'))
    d.append(draw.Text('a'+__superscript(1), 6, x - 2, y + 2))
    d.append(draw.Text(''+__subscript(col), 6, x +1, y + 2))

def draw_head2(d:Drawing,x,y, col):
    d.append(draw.Circle(x, y, 6, fill=node_color, stroke_width=1, stroke='black'))
    d.append(draw.Text('a'+__superscript(2), 6, x - 2, y + 2))
    d.append(draw.Text(''+__subscript(col),    6, x +1 , y + 2))

def draw_node(d:Drawing,x,y, name : str, head :int, col : int):
    d.append(draw.Circle(x, y, 6, fill=node_color, stroke_width=1, stroke='black'))
    d.append(draw.Text(name+__superscript(head), 6, x - 2, y + 2))
    d.append(draw.Text(''+__subscript(col),    6, x +1 , y + 2))

def draw_arrow():
    arrow = draw.Marker(-0.1, -0.51, 0.9, 0.5, scale=4, orient='auto')
    arrow.append(draw.Lines(-0.1, 0.5, -0.1, -0.5, 0.9, 0, fill=arrow_color, close=True))
    return arrow     

def draw_edge_down(d,x1,y1,x2,y2, color = 'black'):
    p = draw.Path(stroke_width=1, stroke=color, marker_end = draw_arrow(),
                  fill_opacity = 0.0)
    
    # w = abs( y2 - y1 )/5
    w = 6*math.log( abs( y2 - y1 )/10 + 1) # hatusta keksitty
    
    p.M(x1+5, y1+2)  

    cx1, cy1 = x1 + 2*w, y1 + 5
    cx2, cy2 = x2 + 2*w, y2 - 10

    p.C(cx1, cy1, 
        cx2, cy2, 
        x2+7, y2-3)  
    d.append(p)      
    
    #d.append( draw.Circle(cx1, cy1, 1) )
    #d.append( draw.Circle(cx2, cy2, 1) )

def draw_edge_up(d,x1,y1,x2,y2, color = 'black'):
    p = draw.Path(stroke_width=1, stroke=color, marker_end = draw_arrow(), fill_opacity = 0.0)
    
    # w = abs( y2 - y1 )/5
    w = 6*math.log( abs( y2 - y1 )/10 +1 ) # hatusta keksitty

    p.M(x1-5, y1-2)  

    cx1, cy1 = x1 - 2*w, y1 - 5
    cx2, cy2 = x2 - 2*w, y2 + 10

    p.C(cx1, cy1, 
        cx2, cy2, 
        x2-7, y2+3)  
    d.append(p)      
    
    #d.append( draw.Circle(cx1, cy1, 1) )
    #d.append( draw.Circle(cx2, cy2, 1) )

def plot_single_row_problem(d :Drawing, row : DrppRow, x, y):
    assert type(row) == DrppRow
    nodes = row.nodes
    #print(nodes)
    rowy = [10 + 20*n for n in range(len(nodes))] 
    #print(rowy)
    last_index = len(nodes) - 1
    for node in nodes:

        index = nodes.index(node)    
        color = 'gray'

        if node.type == Request.A1:
            draw_head1(d, x, rowy[0], 0)
        if node.type == Request.A2:
            draw_head2(d, x, rowy[last_index], 10)        
        if node.type == Request.R1: 
            draw_node(d, x, rowy[index], 'r', 1, node.col)
            draw_edge_up(d, x, rowy[index], x, rowy[0], color)
        if node.type == Request.R2: 
            draw_node(d, x, rowy[index], 'r', 2, node.col)
            draw_edge_down(d, x, rowy[index], x, rowy[last_index], color)
        if node.type == Request.S1: 
            draw_node(d, x, rowy[index], 's', 1, node.col)
            draw_edge_down(d, x, rowy[0], x, rowy[index], color)
        if node.type == Request.S2: 
            draw_node(d, x, rowy[index], 's', 2, node.col)
            draw_edge_up(d, x, rowy[last_index], x, rowy[index], color)

    return d

def convert_bug_nodes(nodes):
    convert = []
    for node in nodes:
        convert.append( Node(node.row, node.col, node.type, None))
        #convert.append( Node(node.row, node.col, node.type, node.id))
    return convert

def convert_bug_arcs(arcs):
    ret = []
    for arc in arcs:
        n_x = Node(arc.x.row, arc.x.col, arc.x.type, None)
        n_y = Node(arc.y.row, arc.y.col, arc.y.type, None)
        n_arc = Arc(n_x, n_y, arc.distance)
        ret.append( n_arc )
    return ret

def plot_single_row_solution(d :Drawing, problem : DrppRow, solution : Route, x, y):
    arcs = convert_bug_arcs(solution.arcs)
    nodes = convert_bug_nodes(problem.nodes)

    rowy = [10 + 20*n for n in range(len(nodes))] 
    
    last_index = len(nodes) - 1
    for node in nodes:
        index = nodes.index(node)    
        if node.type == Request.A1: draw_head1(d, x, rowy[0], 0)
        if node.type == Request.A2: draw_head2(d, x, rowy[last_index], 10)        
        if node.type == Request.R1: draw_node(d,  x, rowy[index], 'r', 1, node.col)
        if node.type == Request.R2: draw_node(d,  x, rowy[index], 'r', 2, node.col)
        if node.type == Request.S1: draw_node(d,  x, rowy[index], 's', 1, node.col)
        if node.type == Request.S2: draw_node(d,  x, rowy[index], 's', 2, node.col)

    for arc in arcs:
        index_x = nodes.index(arc.x)
        index_y = nodes.index(arc.y)

        #if arc.x.type == Request.A1 and arc.y.type == Request.S1:
        if arc.x.col < arc.y.col:
            draw_edge_up(d, x, rowy[index_y], x, rowy[index_x])
        else:
            draw_edge_down(d, x, rowy[index_y], x, rowy[index_x])

    return d

def plot_single_row_solution2(d :Drawing, problem : DrppRow, solution : Route, x, y):
    """
    plot required arcs differently
    """
    arcs = convert_bug_arcs(solution.arcs)
    nodes = convert_bug_nodes(problem.nodes)

    n_cols = 11

    rowy = [10 + 15*n for n in range(n_cols)] 
    
    last_index = n_cols - 1
    for node in nodes:
        index = node.col  
        if node.type == Request.A1: draw_head1(d, x, rowy[0], 0)
        if node.type == Request.A2: draw_head2(d, x, rowy[last_index], 10)        
        if node.type == Request.R1: draw_node(d,  x, rowy[index], 'r', 1, node.col)
        if node.type == Request.R2: draw_node(d,  x, rowy[index], 'r', 2, node.col)
        if node.type == Request.S1: draw_node(d,  x, rowy[index], 's', 1, node.col)
        if node.type == Request.S2: draw_node(d,  x, rowy[index], 's', 2, node.col)

    required = get_required_arcs(nodes)

    for arc in arcs:
        index_x = arc.x.col
        index_y = arc.y.col

        k = arcs.count(arc) # how many times item is in a list

        color = 'black'
        if arc in required: 
            #color = 'gray'
            color = 'red'

        if arc.x.col < arc.y.col:
            for i in range(k):
                xx = x + 3 * i
                draw_edge_down(d, xx, rowy[index_x], xx, rowy[index_y], color)
        else:
            for i in range(k):
                xx = x - 3 * i
                draw_edge_up(d, xx, rowy[index_x], xx, rowy[index_y], color)

    return d

def plot_single_row_solution_nx(sol:Route) -> None:
    D = nx.DiGraph()

    for a in sol.arcs:
        name1 = str(a.x.type) + "_" + str(a.x.col)
        name2 = str(a.y.type) + "_" + str(a.y.col)
        name1 = name1.replace("^","")
        name2 = name2.replace("^","")
        D.add_edge( name1, name2 )

    #'''
    pos_dict = {}
    i = 0
    for n in D.nodes():
        pos_dict[n] = (i, random.randint(1,5))
        i = i + 1
    #'''

    pos = nx.spring_layout(D)    

    options = {
        "font_size": 10,
        "node_size": 1500,
        "node_color": "white",
        "edgecolors": "black",
        "linewidths": 1,
        "width": 1,
    }
    nx.draw_networkx(D, pos_dict, **options)

    # Set margins for the axes so that nodes aren't clipped
    ax = plt.gca() # get the current Axes.
    ax.margins(0.10)
    plt.axis("on")
    plt.show()     