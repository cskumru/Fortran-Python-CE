#!/usr/bin/env python3
"""
Chapter 6: The Overlapping Generations Model
Extracted from CE_Fortran_Chapter_06.ipynb
"""

# Import packages
import numpy as np
from scipy.optimize import root
import matplotlib.pyplot as plt

print("="*60)
print("PROGRAM 6.1: Computation of the long-run equilibrium")
print("="*60)

# Parameters
γ    = 0.5  #Intertemporal elasticity of substitution between consumption (IES)
β    = 0.9  #discount factor
α    = 0.3  #capital share
δ    = 0.0  #depreciation
g    = np.array([0.12,0.12,0.0])  #per capita coefficient of public good provision
by   = 0.0  #debt proportion
κ    = 0.0  #pension wage ratio
n_p  = 0.2  #population growth rate
egam = 1 - 1/γ  #denominator of utility

# Taxes
τw   = 0.0  #labour income tax rate
τr   = 0.0  #capital income tax rate
τc   = 0.0  #consumption tax rate
tax  = 1    #choose which tax to balance the budget
#1 if consumption tax only, 2 if labour and capital income, 3 if labour income only, 4 if capitla income only


L    = (2 + n_p)/(1 + n_p)      #aggregate labour supply
τp   = κ/((2 + n_p)*(1 + n_p))  #payroll tax rate


def eqn(x):
    """
    This function defines the system where all markets should be clear and government budget balanced.
    Input:  K=x[0]: capital stock
            τ=x[1]: the consumption/labour-income/capital-income tax rates to balance the budget
    Output: equi[0]: Capital market surplus
            equi[1]: Government revenue-Government spending
    """
    global c1, c2, c3, a2, a3, τc, τw, τr, τp, A, L, Y, K, B, G, C, r, w
    K  = x[0]
    if   tax == 1:
        τc = x[1]  #government budget balance by consumption tax only
    elif tax == 2:
        τw = x[1]  #government budget balance by labour and capital income tax
        τr = x[1]
    elif tax == 3:
        τw = x[1]  #government budget balance by labour income only
    else:
        τr = x[1]  #government budget balance by capital income only
    k   = K/L     #per capita capital stock
    # Factor price
    r   = α*k**(α - 1.0) - δ  #interest rate
    w   = (1.0 - α)*k**α      #wage rate
    wn  = w*(1.0-τw-τp)       #after tax wage rate
    Rn  = 1.0 + r*(1.0 - τr)  #after tax interest return
    p   = 1.0 + τc            #consumer price
    pen = κ*w                 #pension

    # Individual decisions
    ψ  = (1.0/p)*(1.0 + β**γ*Rn**(γ - 1.0) + β**(2.0*γ)*Rn**(2.0*(γ - 1.0)))**(-1.0)  #consumption fraction
    W  = wn + wn/Rn + pen/Rn**2   #total income
    c1 = ψ*W                      #consumption in period 1
    c2 = (β*Rn)**γ*c1             #consumption in period 2
    c3 = (β*Rn)**γ*c2             #consumption in period 3
    a2 = wn - p*c1                #savings to period 2
    a3 = wn + Rn*a2 - p*c2        #savings to period 3

    # Aggregation
    Y = K**α*L**(1.0-α)                            #output
    A = a2/(1.0+n_p)+a3/(1.0+n_p)**2.0             #aggregate savings
    C = c1 + c2/(1+n_p) + c3/(1+n_p)**2            #aggregate consumption
    B = by*Y                                       #public debt
    G = g[0] + g[1]/(1+n_p) + g[2]/(1.0+n_p)**2.0  #governemnt spending
    T = τc*C + τw*w*L + τr*r*A                     #government revenue (tax revenue)

    # Equilibrium conditions
    equi = np.zeros(2)            #initialize equi
    equi[0] = K + B - A           #capital market surplus
    equi[1] = T - G - (r-n_p)*B   #government surplus

    return equi

# Initial guess
x0 = np.array([0.5,0.5])

# Find root routine
res = root(eqn, x0) #find the k and τ that clears the capital market and balance the government budget

# Utility
U = (c1**egam + β*c2**egam + β**2*c3**egam)/egam  #expected utility for three periods

# Investment
I = (n_p+δ)*K

# Result
if res.success == True:
    print('-------------------------------------------------')
    print('c1'     ,'  |','c2'     ,'  |','c3'     ,'  |','Y '     ,'  |','w '     ,'  |','r '    ,'  |','U ')
    print("%.2f"%c1,  '|',"%.2f"%c2,  '|',"%.2f"%c3,  '|',"%.2f"%Y ,  '|',"%.2f"%w ,  '|',"%.2f"%r,  '|',"%.2f"%U)
    print('-------------------------------------------------')
    print('a2'     ,'  |','a3'     ,'  |','K '     ,'  |','C '     ,'  |','G '     ,'  |','I '    ,'  |')
    print("%.2f"%a2,  '|',"%.2f"%a3,  '|',"%.2f"%K ,  '|',"%.2f"%C ,  '|',"%.2f"%G ,  '|',"%.2f"%I,  '|')
    print('-------------------------------------------------')
    print('τw'     ,'  |','τr'     ,'  |','τc'     ,'  |','τp'     ,'  |','by'     ,'  |','κ '    ,'  |','np ')
    print("%.2f"%τw,  '|',"%.2f"%τr,  '|',"%.2f"%τc,  '|',"%.2f"%τp,  '|',"%.2f"%by,  '|',"%.2f"%κ,  '|',"%.2f"%n_p)
    print('-------------------------------------------------')
else:
    print('No equilibrium found !')

print("\n" + "="*60)
print("PROGRAM 6.2: The OLG model with transitional dynamics")
print("="*60 + "\n")

## Function: factor price:
def factor_prices(i):
    """This function defines multidimensional factor price calculation for period i."""
    global k, K, r, w, wn, Rn, p, pen
    k[i]   = K[i]/L[i]                 #per capita capital stock
    r[i]   = α*k[i]**(α - 1.0)-δ       #interest rate
    w[i]   = (1.0 - α)*k[i]**α         #wage rate
    wn[i]  = w[i]*(1.0-τw[i] - τp[i])  #after tax wage rate
    Rn[i]  = 1.0 + r[i]*(1.0 - τr[i])  #after tax interest return
    p[i]   = 1.0 + τc[i]               #consumer price
    pen[i] = κ[i]*w[max(i-1,0)]        #pension
    return None

## Calculates year at which age j agent is ij
def year(i,j,ij):
    """This function defines the year index"""
    year = i + ij -j  #year i age j period ij (j-1, j+1, j+2)
    if i == 0 or year <= 0:
        year = 0      #initial period
    if i == T or year >= T:
        year = T      #last period
    return year

## Calculating individual decisions in a certain year

def decisions(i):
    """This function defines the decisions of consumption and savings in each period i."""
    global c, a

    # Calculate future and past years
    it1 = year(i, 1, 2)     #time index period i age 1 turns to age 2 (t+1)
    it2 = year(i, 1, 3)     #time index period i age 1 turns to age 3 (t+2)
    itm = year(i, 2, 1)     #time index period i age 2's previous period (t-1)

    # Individual decisions
    W       = wn[i] + wn[it1]/Rn[it1] + pen[it2]/(Rn[it1]*Rn[it2]) + v[i+1]  #expected wealth at period i
                                                                    #v is the compensating lump-sum transfer
    ψ       = (p[i]*(1.0 + β**γ*(p[it1]/(p[i]*Rn[it1]))**(1.0-γ) \
                     + β**(2*γ)*(p[it2]/(p[i]*Rn[it1]*Rn[it2]))**(1.0-γ)))**(-1.0) #consumption fraction
    c[0, i] = W*ψ                                                       #c_1 at period i (young)

    if i == 1 :  #period 1 tax reform starts
        W      = Rn[i]*a[1,0] + wn[i] + pen[it1]/Rn[it1] + v[1]         # W at period 1
        ψ      = (p[i]*(1.0 + β**γ*(p[it1]/(p[i]*Rn[it1]))**(1.0-γ)))**(-1.0)    # ψ at period 1
        c[1,i] = W*ψ                                                    #c_2 at period 1 (middle)
        c[2,i] = (pen[i] + Rn[i]*a[2,itm] + v[0])/p[i]                  #c_3 at period 1 (old)
        a[1,i] = wn[itm] - p[itm]*c[0,itm]                              #a_2 at period 1 (middle)
    else:
        c[1,i] = (β*Rn[i]*p[itm]/p[i])**γ*c[0,itm]                      #c_2 at period t (middle)
        c[2,i] = (β*Rn[i]*p[itm]/p[i])**γ*c[1,itm]                      #c_3 at period t (old)
        a[1,i] = wn[itm] + v[itm+1] - p[itm]*c[0,itm]                   #a_2 at period t (middle)

    if i == 2 :  #period 2
        a[2,i] = wn[itm] + Rn[itm]*a[1,itm] + v[1] - p[itm]*c[1,itm]    #a_3 at period 2 (old)
    else:
        a[2,i] = wn[itm] + Rn[itm]*a[1,itm] - p[itm]*c[1,itm]           #a_3 at period 2 (old)
    return None

## Calculating quantities in a certain year
def quantities(i):
    """This function defines the aggregated quantities of C, A, Y, I, G, B, K in period i."""
    global Y, C, G, A, B, K, I
    itm = year(i,2,1)                                                               #index for t-1

    Y[i] = K[i]**α*L[i]**(1.0 - α)                                                  #output
    C[i] = c[0,i] + c[1,i]/(1.0 + n_p[i]) + c[2,i]/((1.0 + n_p[i])*(1.0+n_p[itm]))    #consumption
    G[i] = g[0] + g[1]/(1.0 + n_p[i]) + g[2]/((1.0 + n_p[i])*(1.0+n_p[itm]))          #government spending
    A[i] = a[1,i]/(1.0 + n_p[i]) + a[2,i]/((1.0 + n_p[i])*(1.0+n_p[itm]))           #savings
    B[i] = by[itm]*Y[i]                                                             #debt

    if i == 0:
        I[i] = (n_p[i] + δ)*K[i]                                                    #investment at period 0

    if i > 0: #linear combination of the adjusted savings, debt
        K[i] = damp*(A[i] - B[i] - Ba[i]) + (1.0 - damp)*K[i]                       #capital stock
        I[i] = (1.0 + n_p[min(i+1, T)])*K[min(i + 1,T)] - (1.0-δ)*K[i]              #investment
    return None

## Equation system to determine the initial equilibrium

def eqns_Initial(x):
    """
    This function defines the system where all markets should be cleared and government budget balanced at period 0.
    Input:  K=x[0]: capital stock
            τ=x[1]: consumption/labour-income/capital-income tax rates
    Output: eqns_Initial[0]: Capital market surplus
            eqns_Initial[1]: Government revenue-Government spending
    """
    global τc, τw, τr
    K[0] = x[0]
    if tax[0] == 1:
        τc[0] = x[1]   #government budget balance by consumption tax only
    elif tax[0] == 2:
        τw[0] = x[1]   #government budget balance by labour and capital income tax
        τr[0] = x[1]
    elif tax[0] == 3:
        τw[0] = x[1]   #government budget balance by labour income only
    else:
        τr[0] = x[1]   #government budget balance by capital income only

    factor_prices(0)   #include factor prices at period 0
    decisions(0)       #include decisions at period 0
    quantities(0)      #include quantities at period 0

    eqns_Initial    = np.zeros(2)           #initial set up, 2 entries
    eqns_Initial[0] = K[0] + B[0] - A[0]    #goods market clearing
    eqns_Initial[1] = τc[0]*C[0] + τw[0]*w[0]*L[0] + τr[0]*r[0]*A[0] - (r[0]-n_p[0])*B[0] - G[0]  #government budget

    return eqns_Initial

## Calculate government parameters
def government(i):
    """This function defines the government parameters at period i."""
    global τc, τw, τr, τp

    # get budget balancing tax rate
    if tax[i] == 1:      #(government surplus-τcC)/C
        τc[i] = ((1.0 + r[i])*B[i] + G[i] - (τw[i]*w[i]*L[i] + τr[i]*r[i]*A[i] \
                + (1.0 + n_p[i])*B[min(i + 1,T)]))/C[i]
    elif tax[i] == 2:    #[government surplus-τw(wL)-τr(rA)]/(wL+rA) assuming same labour and capital income tax
        τw[i] = ((1.0 + r[i])*B[i] + G[i] - (τc[i]*C[i] + \
                 (1.0 + n_p[i])*B[min(i + 1,T)]))/(w[i]*L[i] + r[i]*A[i])
        τr[i] = τw[i]    #same labour and capital income tax
    elif tax[i] == 3:    #[government surplus-τw(WL)]/(wL)
        τw[i] = ((1.0 + r[i])*B[i] + G[i] - (τc[i]*C[i] + τr[i]*r[i]*A[i] + \
                 (1.0 + n_p[i])*B[min(i + 1,T)]))/(w[i]*L[i])
    else:                #[government surplus-τr(rA)]/(rA)
        τr[i] = ((1.0 + r[i])*B[i] + G[i] - (τc[i]*C[i] + τw[i]*w[i]*L[i] + \
                 (1.0 + n_p[i])*B[min(i + 1,T)]))/(r[i]*A[i])

    # get budget balancing social security contribution
    τp[i] = (pen[i]/((2.0+n_p[i])*(1.0+n_p[i-1])))/w[i]    #payroll tax as evenly redistributed pensions

    return None

## Compute household utility
def utility(i):
    """This function defines expected utility at each age for each period i in [0,T]."""
    global U
    if i == 0:
        it1 = 0
        it2 = 0
    else:
        it1 = min(i+1,T)
        it2 = min(i+2,T)

    # Oldest cohort
    U[2,i] = c[2,i]**egam/egam #1 period left

    # Middle cohort
    U[1,i] = c[1,i]**egam/egam + β*c[2,it1]**egam/egam #2 periods left

    # Youngest cohort
    U[0,i] = c[0,i]**egam/egam + β*c[1,it1]**egam/egam + β**2.0*c[2,it2]**egam/egam #all 3 periods

    return None

## Calculating lsra transfers

def lsra():
    """This function calculates social welfare. True to include, False to exclude."""
    global Wl, v, Ba, ustar

    #calculate utility for each generation
    for i in range(1,T+1):
        utility(i)    #get utility for each period i=0,1,2,...T

    # transfers to old generations
    Wl    = np.zeros(T+2)      #initialize T+2 values of wealth (resources of older generations)
    #v     = np.zeros(T+2)      #initialize T+2 values of compensating lump-sum transfer
    Wl[0] = Rn[1]*a[2,1] + pen[1] + v[0]                                #wealth at period 0
    Wl[1] = Rn[1]*a[1,1] + wn[1] + pen[2]/Rn[2] +v[1]                   #wealth at period 1
    #v: required transfer that bring older cohorts in the reform year from their current utility level
        #back to their initial equilibrium utilities
    v[0]  = v[0] + Wl[0]*((U[2,0]/U[2,1])**(1.0/egam)-1.0)  #v-1        #from U_{3,1} to U_{3,0} (old generation)
    v[1]  = v[1] + Wl[1]*((U[1,0]/U[1,1])**(1.0/egam)-1.0)  #v0         #from U_{2,1} to U_{2,0} (middle generation)
    Ba[2] = v[0]/((1.0 + n_p[0])*(1.0 + n_p[1])) + v[1]/(1.0 + n_p[1])  #debt or assets of the agency per capita of workers

    #Calculate the following separated terms of the equation to solve for U^*.
    # long run equilibrium (last period)
    Wl[T+1] = wn[T] + wn[T]/Rn[T] + pen[T]/Rn[T]**2.0 + v[T+1]          #old generation wealth at period T+1
    Pvv     = v[T+1]*(1.0+r[T])/(r[T]-n_p[T])                           #v(1+r)/(r-n_p) in period T part
    sum1    = Wl[T+1]*(1.0+r[T])/(r[T]-n_p[T])                          #wl(1+r)/(r-n_p) in period T part
    sum2    = Wl[T+1]*(U[0,T]*egam)**(-1.0/egam)*(1.0+r[T])/(r[T]-n_p[T])  #normalized Wl/Ut in period T part

    # transition path (backward induction)
    for i in range(T-1,0,-1): # from T to 1.
        it1     = year(i, 1, 2)   #year index as t+1
        it2     = year(i, 1, 3)   #year index as t+2
        Wl[i+1] = wn[i] + wn[it1]/Rn[it1] + pen[it2]/(Rn[it1]*Rn[it2]) + v[i+1] #wealth at period i
        Pvv     = Pvv*(1.0 + n_p[it1])/(1.0 + r[it1]) + v[i+1]                  #v(1+np)/(1+r) part
        sum1    = sum1*(1.0 + n_p[it1])/(1.0 + r[it1]) + Wl[i+1]                #Wl(1+np)/(1+r) part
        sum2    = sum2*(1.0 + n_p[it1])/(1.0 + r[it1]) + Wl[i+1]*(U[0,i]*egam)**(-1.0/egam)  # normalized Wl/Ut part

    # calculate ustar for future generations
    ustar = ((sum1 - Ba[2] - Pvv)/sum2)**egam/egam  #the identical utility level for future generations

    # calculate transfers to future generations and debt of LSRA
    for i in range(1,T+1):
        v[i+1] = v[i+1] + Wl[i+1]*((ustar/U[0,i])**(1.0/egam) - 1.0)  #lump-sum transfers for future cohorts
        if i == 2:
            Ba[2] = (Ba[2] + v[2])/(1.0 + n_p[2])                   #debt or assets of the agency per capita of workers
        if i > 2:
            Ba[i] = ((1.0 + r[i-1])*Ba[i-1] + v[i])/(1.0 + n_p[i])#debt or assets of the agency per capita of workers

    return None

## Solves for transition path using Gauss-Seidel

def get_Transition():
    """This function calculates each period economy and checks for market clearing conditions."""

    # initialize values from initial equilibrium
    K[:] = K[0]  #initial capital
    nmarket = 0  #iteration index

    for ite in range(1,itermax+1):

        # get prices, decisions and quantities for each period i
        for i in range(1,T+1):
            factor_prices(i)

        for i in range(1,T+1):
            decisions(i)

        if lsra_on: #true or false to include/exclude welfare analysis
            lsra()

        for i in range(1,T+1):
            quantities(i)

        for i in range(1,T+1):
            government(i)

        # check for the number of markets in equilibrium and whether cleared
        nmarket = 0
        for i in range(1,T+1):
            if abs(Y[i] - C[i] - I[i] - G[i])/Y[i] < tol : #if yes, consider as market cleared
                nmarket = nmarket + 1

        print('Iteration: ', ite, 'Markets: ', nmarket, 'Diff', np.max(np.absolute(Y - C - I - G)/Y))

        if nmarket == T:
            break #exist loop

    if ite == itermax:
        print('!!! No equilibrium found !!!')

    return None

# Parameters
T = 25                #transition periods
γ = 0.5               #IES or risk aversition
egam = 1 - 1/γ        #denominator of CRRA utility function for easier use
β = 0.9               #discount factor
α = 0.3               #capital share
δ = 0.0               #depreciation
tol = 1e-5            #tolerance
damp = 0.25           #converging speed
itermax = 1000        #maximum iteration
g = np.array([0.12, 0.12, 0.0])   #government parameter g1, g2, g3

# Time-variation variables
by = np.zeros(T+1)         #initial debt proportion
κ = np.zeros(T+1)          #initial pension wage ratio
n_p = np.zeros(T+1) + 0.2  #initial growth rate
tax = np.ones(T+1)         #initial tax scheme
lsra_on = False            #True: open for welfare analysis; False: close for welfare analysis

# Model variables all set to be zero
w   = np.zeros(T+1); r = np.zeros(T+1); wn = np.zeros(T+1); Rn = np.zeros(T+1); p = np.zeros(T+1); τp = np.zeros(T+1)
pen = np.zeros(T+1); K = np.zeros(T+1); L  = np.zeros(T+1); Y  = np.zeros(T+1); A = np.zeros(T+1); C  = np.zeros(T+1)
I   = np.zeros(T+1); B = np.zeros(T+1); G  = np.zeros(T+1); Ba = np.zeros(T+1); k = np.zeros(T+1)
a   = np.zeros((3,(T+1))); c = np.zeros((3,(T+1))); U = np.zeros((3,(T+1))); v = np.zeros(T+2)

# Set Reform values (uncomment to get the corresponding table)
tax[1:] = 2                                #table 6.2
# tax[1:] = 4                                #table 6.3
# tax[1:] = 3                                #table 6.4
# tax[1:] = 3; by[1:] = -0.058857            #table 6.5
# κ[1:] = 0.5                                #table 6.6
# by[1:] = 0.0986                            #table 6.7
# n_p[1:] = 0.0                              #table 6.8
# n_p[1:] = 0.0; κ[:] = 0.5; g[:] = 0.0      #table 6.9

# Get labour supply and pension payments
L = (2.0 + n_p)/(1.0 + n_p)       #aggregate labour supply
τp = κ/((2.0 + n_p)*(1.0 + n_p))  #payroll tax rate

# Initialize tax rates
τw = np.zeros(T+1); τr= np.zeros(T+1); τc = np.zeros(T+1)

# Initialize assets, LSRA payments and debt holdings
a  = np.zeros((3,(T+1))); v = np.zeros(T+2); Ba = np.zeros(T+1);

# Initial Guess
x0 = np.zeros(2) + 0.7

# Solve the steady state equation system
print("\nSolving initial equilibrium...")
res = root(eqns_Initial, x0)

# Check whether the solution is valid
if res.success == False:
    print('!!! No equilibrium found !!!')
else:
    print("Initial equilibrium found successfully!\n")

print("Running transition dynamics without LSRA...")
get_Transition()
print('\nDone with no LSRA\n')
for i in range(T+1):
    utility(i)

U_no_lsra = U.copy()

# Now run with LSRA
print("\n" + "="*60)
print("Running transition dynamics WITH LSRA (welfare analysis)")
print("="*60 + "\n")

# Reset for LSRA run
lsra_on = True
# Reset capital stock
K[:] = K[0]

get_Transition()

print('\nU*=',ustar)
U_lsra = U.copy()

# Plotting
print("\n" + "="*60)
print("Generating plots...")
print("="*60 + "\n")

Time = list(range(T+1))

fig, axs = plt.subplots(4, 3,figsize=(15,15))

for j in range(3):
    for i in range(4):
        axs[i,j].axvline(x=1.0,color='r', linestyle='dotted')
        axs[i,j].set_xlabel('Time')


axs[0,0].plot(K)
axs[0,0].set_ylabel('K')

axs[0,1].plot(c[0,:])
axs[0,1].set_ylabel('c1')

axs[0,2].plot(Time, c[1,:])
axs[0,2].set_ylabel('c2')

axs[1,0].plot(Time, c[2,:])
axs[1,0].set_ylabel('c3')

axs[1,1].plot(Time, τc)
axs[1,1].set_ylabel('τc')

axs[1,2].plot(Time, τw)
axs[1,2].set_ylabel('τw')

axs[2,0].plot(Time, τr)
axs[2,0].set_ylabel('τr')

axs[2,1].plot(Time, τp)
axs[2,1].set_ylabel('τp')

axs[2,2].plot(Time, w)
axs[2,2].set_ylabel('w')

axs[3,0].plot(Time, r)
axs[3,0].set_ylabel('r')

axs[3,1].plot(Time, U_no_lsra[0,:],label='no lsra')
axs[3,1].plot(Time, U_lsra[0,:],label='lsra')
axs[3,1].set_ylabel('U')
axs[3,1].legend(loc='upper right')

fig.delaxes(axs[3,2])

plt.tight_layout()
plt.savefig('chapter_06_results.png', dpi=150, bbox_inches='tight')
print("Plot saved as 'chapter_06_results.png'")
plt.close()

print("\n" + "="*60)
print("Chapter 6 execution completed successfully!")
print("="*60)
