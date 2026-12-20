"""Numerical schemes: EM (truncated/reflected), BEM, Lamperti-backward Euler (LBE), drift-implicit Milstein, tamed Euler."""


import numpy as np 
import matplotlib.pyplot as plt
import os


# Directory of the current Python file
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# Figure directory
FIGURE_DIR = os.path.join(BASE_DIR, "..", "figures")



def f(x, kappa, theta_nu) :
    """Function appearing after Lamperti transformation applied on CIR SDE"""
    return(1/2 * kappa * (theta_nu/x - x))



def solve_CIR(M, N, T, Dt, L_Dt, x0, kappa, sigma, theta_nu, seed) :
    """Solve CIR equation using Lamperti transformation and Backward Euler Maruyama scheme"""

    #Fix seed
    np.random.seed(seed)

    #Solution
    print("Compute solution")

    #Brownian motion increment
    BM = np.random.normal(0, np.sqrt(Dt), (M, N))

    #Solution initialization
    X_sol= np.zeros((M, N+1))
    X_sol[:, 0] = x0

    #Filling loop
    for i in range(N) :
        X_sol[:, i+1] = 1/(2 + kappa * Dt) * (X_sol[:, i] + 1/2 * sigma * BM[:, i] + np.sqrt((X_sol[:, i] + 1/2 * sigma * BM[:, i])**2 + (2 + kappa * Dt) * (kappa * theta_nu * Dt)))


    #L2 errors
    L_errors = []

    #Loop over test timesteps
    for dt in L_Dt :

        #Display
        print(f"Experiment: dt={dt}")

        #Time configuration
        N_sim = int(T/dt)

        #Adapted Brownian increment
        ratio = int(dt/Dt)
        BM_sim = BM.reshape(M, N_sim, ratio).sum(axis=2)
        
        #simulation initialization
        X_sim= np.zeros((M, N_sim+1))
        X_sim[:, 0] = x0

        #Filling loop
        for i in range(N_sim) :
            X_sim[:, i+1] = 1/(2 + kappa * dt) * (X_sim[:, i] + 1/2 * sigma * BM_sim[:, i] + np.sqrt((X_sim[:, i] + 1/2 * sigma * BM_sim[:, i])**2 + (2 + kappa * dt) * (kappa * theta_nu * dt)))

        L_errors.append(np.mean(np.abs(X_sim[:, -1] - X_sol[:, -1])**2))

    return(L_errors)



def error_analysis(L_Dt, L_errors) :
    """Display error trend from CIR solutions"""

    #Linear regression
    q, C = np.polyfit(np.log(L_Dt), np.log(L_errors), 1)
    residuals = np.sqrt(np.sum(np.abs(np.log(L_errors) - (q*np.log(L_Dt)+C))**2))
    print(residuals)
    print(f"Intercept: C={C}")
    print(f"Slope: q={q}")

    #Display errors
    plt.plot(L_Dt, L_errors, label="CIR error")
    plt.plot(L_Dt, np.exp(-3) * L_Dt**2, label="Reference")

    #Display parameters
    plt.title(f"Errors vs sqrt(dt). Intercept={C:.4f}, slope={q:.4f}, residuals={residuals:.4f}")
    plt.xlabel("dt")
    plt.xscale("log")
    plt.xlim(1e-4, 1e-2)
    plt.ylabel("Error")
    plt.yscale("log")
    plt.ylim(1e-9, 1e-6)
    plt.legend()
    plt.savefig(
    os.path.join(FIGURE_DIR, "convergence_CIR.png"), bbox_inches="tight")
    plt.show()