"""E1 - Reproduction of Fig. 1 (CIR, LBE, L2 error at T). See ROADMAP.md section 3."""


import numpy as np 
import matplotlib.pyplot as plt
import sys
from pathlib import Path

# Add parent directory to Python path
ROOT_DIR = Path(__file__).resolve().parent.parent
sys.path.append(str(ROOT_DIR))

# Import function
from src.schemes import solve_CIR, error_analysis

#Seed
SEED = 42

#Time configuration
T = 1
Dt = 2**-15
N = int(T/Dt)
L_Dt = np.array([2**-8, 2**-9, 2**-10, 2**-11])

#CIR parameters
theta = 0.125
kappa = 2
sigma = 0.5
theta_nu = theta - sigma**2 / (4 * kappa)

#Initial value
y0 = theta
x0 = np.sqrt(y0)

#Experiment configuration
M = 1000

#Launch experiment
L_errors = np.array(solve_CIR(M, N, T, Dt, L_Dt, x0, kappa, sigma, theta_nu, SEED))

#Error analysis
error_analysis(L_Dt, L_errors)