#Sonny Maiorino
#12/3/26 -  
#EMA 4307 - Kinetics of Materials
#4.4 - Coarsening of Gamma' During Service

#import libraries
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from scipy.optimize import curve_fit #to get through origin
from sklearn.metrics import r2_score #literally JUST for r-squared value lol
from scipy.interpolate import interp1d #interpolates 1-dimensional data

#consts
R = 8.314 #units: J / (mol * K)
V_m = 7.0e-6 #units: m^3 / mol
X_E = 0.14 #units: none
D_Al_0 = 1.9e-4 #units: m^2 / s
Q_Al = 270000.00 #units: J / mol
kelvin850 = 850.0 + 273
kelvin950 = 950.0 + 273
T_serv = 880 + 273 #units: K

#data (works all good yay)
times = np.array([0, 100, 300, 1000, 2000, 5000, 10000]) * 3600.0
r_850 = np.array([100.0e-9, 102.9e-9, 104.8e-9, 112.8e-9, 122.3e-9, 146.9e-9, 170.5e-9])
r_950 = np.array([100.0e-9, 111.5e-9, 128.0e-9, 170.5e-9, 204.4e-9, 279.6e-9, 333.3e-9])

#4.4.1 - Graphing r^3 vs. t (each t), then finding K (units: m^3/s)
#Forced fit function to get going through the origin (0,0)
def func(x, a):
    return a * x

r_850_3 = np.pow(r_850, 3) #n = 3 in the orginal 
coefficients_850 = np.polyfit(times, r_850_3, 1) #1 for linear
polynomial_850 = np.poly1d(coefficients_850) #forms a polynomial function
xRange_850 = np.linspace(min(times), max(times), times.size)
yCurve_850 = polynomial_850(xRange_850)
popt_850, pcov_850 = curve_fit(func, times, r_850_3)
K_850 = popt_850[0]
rSquared_850 = r2_score(r_850_3, func(times, popt_850))

r_950_3 = np.pow(r_950, 3)
coefficients_950 = np.polyfit(times, r_950_3, 1) #1 for linear
polynomial_950 = np.poly1d(coefficients_950) #forms a polynomial function
xRange_950 = np.linspace(min(times), max(times), times.size)
yCurve_950 = polynomial_950(xRange_950)
popt_950, pcov_950 = curve_fit(func, times, r_950_3)
K_950 = popt_950[0]
rSquared_950 = r2_score(r_950_3, func(times, popt_950))

#setting graph styles
sns.set_style("darkgrid")
sns.set_theme("paper")
sns.set_palette("bright")

#actually making the graphs
fig, ax = plt.subplots(1, 2)
ax[0].scatter(times, r_850_3, color = "k")
#ax[0].plot(xRange_850, yCurve_850, label=f'{polynomial_850}')
ax[0].plot(times, func(times, popt_850), label = f'{popt_850}', color = "g") #slope is just a
ax[0].set_xlabel(r"$t \text{ } (s)$", fontname = "Times New Roman", fontsize = 12)
ax[0].set_ylabel(r"$\bar{r}^3 \text{ } (m^3)$", fontname = "Times New Roman", fontsize = 12)
ax[0].set_title(f"Lifshitz–Slyozov–Wagner @ 850 C\n($R^2$ = {rSquared_850})", fontname = "Times New Roman", fontsize = 18)
ax[0].legend()

ax[1].scatter(times, r_950_3, color = "k")
#ax[1].plot(xRange_950, yCurve_950, label=f'{polynomial_950}')
ax[1].plot(times, func(times, popt_950), label = f'{K_950}', color = "r") #slope is just a
ax[1].set_xlabel(r"$t \text{ } (s)$", fontname = "Times New Roman", fontsize = 12)
ax[1].set_ylabel(r"$\bar{r}^3 \text{ } (m^3)$", fontname = "Times New Roman", fontsize = 12)
ax[1].set_title(f"Lifshitz–Slyozov–Wagner @ 950 C\n($R^2$ = {rSquared_950})", fontname = "Times New Roman", fontsize = 18)
ax[1].legend()

plt.show()
'''
SOMEHOW get the K values for each temperature via linear regression
'''
#Does data follow t^(1/3) kinetics?

#4.4.2 - Calculating surface energy for each T
def cowabunga(T, K): #because surf aka surface lol
    num = 9 * K * R * T
    denom = 8 * V_m * X_E * D_Al(T)
    return num / denom

def D_Al(temp):
    return D_Al_0 * np.exp((-1 * Q_Al) / (R * temp))

gamma_s_850 = cowabunga(kelvin850, K_850)
gamma_s_950 = cowabunga(kelvin950, K_950)
print(f'(m^3/s) K_850 = {K_850} and K_950 = {K_950}')
print(f'(J/m^2) gamma_s_850 = {gamma_s_850} and gamma_s_950 = {gamma_s_950}')


#4.4.3 - Graphing ln(KT) vs. 1/T (only 2 points)
x = np.array([(1/kelvin850), (1/kelvin950)])
y = np.array([np.log(K_850 * kelvin850), np.log(K_950 * kelvin950)])
coefficients_x = np.polyfit(x, y, 1) #1 for linear
polynomial_y = np.poly1d(coefficients_x) #forms a polynomial function
xRange_x = np.linspace(min(x), max(x), len(x))
yCurve_y = polynomial_y(x)

plt.plot(xRange_x, yCurve_y)
plt.xlabel(r"$1/T \text{ } (K^{-1})$", fontname = "Times New Roman", fontsize = 12)
plt.ylabel(r"$\bar{r}^3 \text{ } (m^3)$", fontname = "Times New Roman", fontsize = 12)
plt.title("Activation Energy Curve", fontname = "Times New Roman", fontsize = 18)
plt.show()

#E_a = -1 * (y[1] - y[0]) / (x[1] - x[0])   #slope = activation energy
#-1 to avoid getting a negative number b/c kelvin850 comes SECOND in order
E_a = -1 * polynomial_y.c[0]
print(f'Activation Energy: E_a = {E_a} compared to Q_Al = {Q_Al}')
#compare to Q_Al for diffusion
#Why plot KT instead of just K?


#4.4.4 - Predict K @ T_serv and time (in HOURS)

y_f = interp1d(xRange_x, yCurve_y, 'linear') #interpolating the GRAPHED data
test1 = y_f(1 / T_serv) #this gets you a ln(KT) value
K_T_serv = np.exp(test1) / T_serv #is so small that it becomes 0
print(f'The K value @ T_serv is {K_T_serv} m^3 / s')


time_serv_seconds = (pow(300e-9, 3) - pow(100e-9, 3)) / K_T_serv #units: s (from m^3 / (m^3 / s) )
time_serv_hrs = time_serv_seconds / 3600.0 #units: hrs
print(f'From {K_T_serv}, the Time to Serve: {time_serv_hrs} h')
