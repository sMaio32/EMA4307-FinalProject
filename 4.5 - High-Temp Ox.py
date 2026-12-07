#Sonny Maiorino
#12/3/26 -  
#EMA 4307 - Kinetics of Materials
#4.5 - High-Temp Ox

#import libraries
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.optimize import curve_fit #for passing thru origin
from sklearn.linear_model import LinearRegression #also for passing thru origin
from sklearn.metrics import r2_score #literally JUST for r-squared value lol

#consts
R = 8.314 #units: J / (mol * K)

#data
times = np.array([1, 5, 10, 25, 50, 100]) #units: h
m_a_950 = np.array([0.0067, 0.0151, 0.0218, 0.0339, 0.0480, 0.0689]) #units: mg/cm^2
m_a_1050 = np.array([0.0261, 0.0569, 0.0817, 0.1274, 0.1840, 0.2525]) #units: mg/cm^2
m_a_1150 = np.array([0.0829, 0.1744, 0.2595, 0.3973, 0.5690, 0.8061]) #units: mg/cm^2

#4.5.1 - Plot (m_a)^2 vs. t for EACH T to find k_P (just the slope)
#Afterwards, Plot 4 is a log-log plot to confirm parabolic behavior

#must manipulate data BEFORE setting up linear regression
SQUARED_m_a_950 = np.pow(m_a_950, 2)
SQUARED_m_a_1050 = np.pow(m_a_1050, 2)
SQUARED_m_a_1150 = np.pow(m_a_1150, 2)

def func(x, a): #forces fit thru origin
    return a * x

#setting up linear regression curves that MUST GO THROUGH ORIGIN
coefficients_950 = np.polyfit(times, SQUARED_m_a_950, 1) #1 for linear
polynomial_950 = np.poly1d(coefficients_950) #forms a polynomial function
xRange_950 = np.linspace(min(times), max(times), times.size)
yCurve_950 = polynomial_950(xRange_950)
popt_950, pcov_950 = curve_fit(func, times, SQUARED_m_a_950)
rSquared_950 = r2_score(SQUARED_m_a_950, func(times, popt_950))

coefficients_1050 = np.polyfit(times, SQUARED_m_a_1050, 1) #1 for linear
polynomial_1050 = np.poly1d(coefficients_1050) #forms a polynomial function
xRange_1050 = np.linspace(min(times), max(times), times.size)
yCurve_1050 = polynomial_1050(xRange_1050)
popt_1050, pcov_1050 = curve_fit(func, times, SQUARED_m_a_1050)
rSquared_1050 = r2_score(SQUARED_m_a_1050, func(times, popt_1050))

coefficients_1150 = np.polyfit(times, SQUARED_m_a_1150, 1) #1 for linear
polynomial_1150 = np.poly1d(coefficients_1150) #forms a polynomial function
xRange_1150 = np.linspace(min(times), max(times), times.size)
yCurve_1150 = polynomial_1150(xRange_1150)
popt_1150, pcov_1150 = curve_fit(func, times, SQUARED_m_a_1150)
rSquared_1150 = r2_score(SQUARED_m_a_1150, func(times, popt_1150))

#setting graph styles
sns.set_style("darkgrid")
sns.set_theme("paper")
sns.set_palette("bright")

#actually making the graphs
fig, ax = plt.subplots(2, 2)
ax[0, 0].scatter(times, SQUARED_m_a_950, color = "k") #top left
ax[0, 0].plot(times, func(times, popt_950), label = f'{popt_950}', color = "g")
#ax[0, 0].plot(xRange_950, func(xRange_950, popt), label = f'{polynomial_950}')
ax[0, 0].set_xlabel(r"$t \text{ } (h^{-1})$", fontname = "Times New Roman", fontsize = 12)
ax[0, 0].set_ylabel(r"$(m / \Delta A)^2 \text{ } (mg / cm^2)$", fontname = "Times New Roman", fontsize = 12)
ax[0, 0].set_title(f"Diffusion-Controlled Oxidation @ 950 C\n(R^2 = {rSquared_950})", fontname = "Times New Roman", fontsize = 12)
ax[0, 0].legend()

ax[0, 1].scatter(times, SQUARED_m_a_1050, color = "k") #top right
ax[0, 1].plot(times, func(times, popt_1050), label = f'{popt_1050}', color = "r")
ax[0, 1].set_xlabel(r"$t \text{ } (h^{-1})$", fontname = "Times New Roman", fontsize = 12)
ax[0, 1].set_ylabel(r"$(m / \Delta A)^2 \text{ } (mg / cm^2)$", fontname = "Times New Roman", fontsize = 12)
ax[0, 1].set_title(f"Diffusion-Controlled Oxidation @ 1050 C\n(R^2 = {rSquared_1050})", fontname = "Times New Roman", fontsize = 12)
ax[0, 1].legend()

ax[1, 0].scatter(times, SQUARED_m_a_1150, color = "k") #bottom left
ax[1, 0].plot(times, func(times, popt_1150), label = f'{popt_1150}', color = "b")
ax[1, 0].set_xlabel(r"$t \text{ } (h^{-1})$", fontname = "Times New Roman", fontsize = 12)
ax[1, 0].set_ylabel(r"$(m / \Delta A)^2 \text{ } (mg / cm^2)$", fontname = "Times New Roman", fontsize = 12)
ax[1, 0].set_title(f"Diffusion-Controlled Oxidation @ 1150 C\n(R^2 = {rSquared_1150})", fontname = "Times New Roman", fontsize = 12)
ax[1, 0].legend()

#this one is the confirmation log-log plot

checkLogX = np.log10(times)
checkLogY = np.log10(m_a_950)
coefficients_checkLog = np.polyfit(checkLogX, checkLogY, 1) #1 for linear
polynomial_checkLog = np.poly1d(coefficients_checkLog) #forms a polynomial function
xRange_checkLog = np.linspace(min(checkLogX), max(checkLogX), checkLogX.size)
yCurve_checkLog = polynomial_checkLog(xRange_checkLog)
rSquared_checkLog = r2_score(checkLogY, yCurve_checkLog) #your scatterplot data (left) against the best fit curve (right)


ax[1, 1].scatter(checkLogX, checkLogY, color = "k") #bottom right
ax[1, 1].plot(xRange_checkLog, yCurve_checkLog, label = f'{polynomial_checkLog}', color = "g")
ax[1, 1].set_xlabel(r"$ln(t)$", fontname = "Times New Roman", fontsize = 12)
ax[1, 1].set_ylabel(r"$ln((m / \Delta a)^2)$", fontname = "Times New Roman", fontsize = 12)
ax[1, 1].set_title(f"log-log Verification Curve @ 950 C\n($R^2$ = {rSquared_checkLog})", fontname = "Times New Roman", fontsize = 12)
ax[1, 1].legend()

plt.show()

k_P_950 = polynomial_950.c[0]
k_P_1050 = polynomial_1050.c[0]
k_P_1150 = polynomial_1150.c[0]
print(f'Slopes: @ 950 = {k_P_950}, @ 1050 = {k_P_1050}, @ 1150 = {k_P_1150}')


#4.5.2 - Find Q_oxide and k_P_0 from an Arrhenius plot
#Afterwards, compare Q_oxide with published a-Al2O3 values
arrheniusX = np.array([1.0 / (950 + 273), 1.0 / (1050 + 273), 1.0 / (1150 + 273)])
arrheniusY = np.array([k_P_950, k_P_1050, k_P_1150])

coefficients_arrhenius = np.polyfit(arrheniusX, arrheniusY, 1) #1 for linear
polynomial_arrhenius = np.poly1d(coefficients_arrhenius) #forms a polynomial function
xRange_arrhenius = np.linspace(min(arrheniusX), max(arrheniusX), arrheniusX.size)
yCurve_arrhenius = polynomial_arrhenius(xRange_arrhenius)

fig, ax = plt.subplots()
ax.scatter(arrheniusX, arrheniusY, color = "k")
ax.plot(xRange_arrhenius, yCurve_arrhenius, label = f'{polynomial_arrhenius}', color = "orange")
plt.xlabel(r"$1/T \text{ } (K^{-1}$)", fontname = "Times New Roman", fontsize = 12)
plt.ylabel(r"$ln(k_p)$", fontname = "Times New Roman", fontsize = 12)
plt.title(r"Arrhenius Curve for $Q_{ox}$ and $k_p^{\circ}$", fontname = "Times New Roman", fontsize = 18)
ax.legend()
plt.show()

#set up NumPy array of slope and y-intercept values
slope = polynomial_arrhenius.c[0]
yInt = polynomial_arrhenius.c[1]
Q_ox = -1 * slope * R #units: J/mol 
k_P_0 = np.exp(yInt) #units: same as k_P (weird things)
print(f'Q = {Q_ox} and k_P_0 = {k_P_0}')



#4.5.4 - Calculate time for T_surf = T_serv + 50 (in C) to reach x_c = 5 um
#governing equation: mass gain (m/A) = rho * x
T_serv = 880 + 273 #units: K
T_surf = T_serv + 50
x_c = 5 #units: um
rho = 3.95 #units: g / cm^3
#also need: k_p_0, Q_ox
def massGainFromThickness(thick): #convert rho to mg / cm^3 and x to cm
    rho_mg = rho * 1000
    thick_cm = thick * 10e-4
    return rho_mg * thick_cm
#at end, rearrange for t = (m/a)^2 / k_P

k_P = k_P_0 * np.exp((-1 * Q_ox) / (R * T_surf))
t_surf = pow(massGainFromThickness(x_c), 2) / k_P #units: h
print(f'The lifetime: {t_surf} h')