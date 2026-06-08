import numpy as np

# 5.2 - Integration over angle mu

def quadrature():
    """Returns the arrays x and w which contain the nodes and weights for a five-
    points Gaussian quadrature"""
    x = np.array([0.95308992295, 
                  0.76923465505, 
                  0.50000000000, 
                  0.23076534495, 
                  0.04691007705])
    
    w = np.array([0.11846344250, 
                  0.23931433525, 
                  0.28444444444, 
                  0.23931433525, 
                  0.11846344250])
    return x, w
    