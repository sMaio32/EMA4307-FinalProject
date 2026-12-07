#Sonny Maiorino
#11/15/26 - 
#EMA 4307 - Kinetics of Materials
#4.3 - Aging Heat Treatment - JMAK Kinetics 

#import libraries
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns

#consts
WAVELENGTH = 220E-6 #units: m (from um)
l = (float) (WAVELENGTH) / 2
R = 8.314 #units: J / (mol * K)
T_age = 955 + 273 #units: K

#data
times_950 = np.array([0.25, 0.35, 0.45, 0.55, 0.65, 0.8, 0.95, 1.1, 1.3, 1.55])
f_950 = np.array([0.035, 0.069, 0.152, 0.250, 0.346, 0.508, 0.651, 0.781, 0.890, 0.979])

times_1000 = np.array([0.9, 1.3, 1.7, 2.1, 2.5, 3, 3.5, 4.1, 4.8, 5.7])
f_1000 = np.array([0.039, 0.087, 0.145, 0.250, 0.353, 0.502, 0.643, 0.781, 0.888, 0.965])
    
#4.3.1 - Avrami graph
def avrami431(f):
    uhhhh = np.log(-np.log(1 - f))
    return uhhhh

#set up linear regression yippee
'''
def linearRegression(graph, x, y, numDataPoints):
    coefficients = np.polyfit(x, y, 1) #1 for linear
    polynomial = np.poly1d(coefficients) #forms a polynomial function
    xRange = np.linspace(min(x), max(y), numDataPoints)
    yCurve = polynomial(xRange)
    graph.plot(xRange, yCurve, label=f'{polynomial}')
    return
'''

#unfortunately you CAN'T use a function because it screws up values by carrying things over
#also polynomial is only defined in the scope of the function but has to be accessed later
x_950 = np.log(times_950)
y_950 = avrami431(f_950)
coefficients_950 = np.polyfit(x_950, y_950, 1) #1 for linear
polynomial_950 = np.poly1d(coefficients_950) #forms a polynomial function
xRange_950 = np.linspace(min(x_950), max(x_950), x_950.size)
yCurve_950 = polynomial_950(xRange_950)

x_1000 = np.log(times_1000)
y_1000 = avrami431(f_1000)
coefficients_1000 = np.polyfit(x_1000, y_1000, 1) #1 for linear
polynomial_1000 = np.poly1d(coefficients_1000) #forms a polynomial function
xRange_1000 = np.linspace(min(x_1000), max(x_1000), x_1000.size)
yCurve_1000 = polynomial_1000(xRange_1000)

#setting graph styles
sns.set_style("darkgrid")
sns.set_theme("paper")
sns.set_palette("bright")

#actually making the graphs
fig, ax = plt.subplots(1, 2)
ax[0].scatter(x_950, y_950, color = "k")
#linearRegression(ax[0], x_950, y_950, x_950.size)
ax[0].plot(xRange_950, yCurve_950, label=f'{polynomial_950}', color = "g")
ax[0].set_xlabel(r"$ln(t)$", fontname = "Times New Roman", fontsize = 12)
ax[0].set_ylabel(r"$ln(-ln(1-f))$", fontname = "Times New Roman", fontsize = 12)
ax[0].set_title(r"Linearized Avrami Plot @ 950 C", fontname = "Times New Roman", fontsize = 18)
ax[0].legend()

ax[1].scatter(x_1000, y_1000, color = "black")
ax[1].plot(xRange_1000, yCurve_1000, label=f'{polynomial_1000}', color = "r")
ax[1].set_xlabel(r"$ln(t)$", fontname = "Times New Roman", fontsize = 12)
ax[1].set_ylabel(r"$ln(-ln(1-f))$", fontname = "Times New Roman", fontsize = 12)
ax[1].set_title(r"Linearized Avrami Plot @ 1000 C", fontname = "Times New Roman", fontsize = 18)
#linearRegression(ax[1], x_1000, y_1000, x_1000.size)
ax[1].legend()

plt.show()

#calculation time!!!
#finding n (use the slope of the linear regression line)
n_950 = polynomial_950.c[0]
n_1000 = polynomial_1000.c[0]
print(f'4.3.1 - n_950 = {n_950} and n_1000 = {n_1000}')
#Interpretation of n: quadratic/cubic/etc.

#finding k (use the y-intercept of the linear regression line)
#use linear regression line 
b_950 = polynomial_950(0) #<---- extrapolation needed
k_950 = np.exp(b_950)
b_1000 = polynomial_1000(0)
k_1000 = np.exp(b_1000)
print(f'4.3.1 - From {b_950} and {b_1000} -------> k_950 = {k_950} and k_1000 = {k_1000}')

#calculate t_0.5 at each T
num = -1 * np.log(0.5)
t_half_950 = pow((num/k_950), (1.0 / n_950))
t_half_1000 = pow((num/k_1000), (1.0 / n_1000))
print(f'4.3.1 - t_50 for 950 is {t_half_950} s, while t_50 for 1000 is {t_half_1000} s')


#4.3.2 - effective rate constant
K_prime_950 = pow(k_950, (1 / n_950))
K_prime_1000 = pow(k_1000, (1 / n_1000))
print(f'The rate constants are K\'_950 = {K_prime_950} h_-1 and K\'_1000 = {K_prime_1000} h_-1')

#plotting ln(K') vs. 1/T
y = [np.log(K_prime_950), np.log(K_prime_1000)] #ln(K')
x = [(float) (1) / (950 + 273), (float) (1) / (1000 + 273)] #1/T
coefficients_x = np.polyfit(x, y, 1) #1 for linear
polynomial_y = np.poly1d(coefficients_x) #forms a polynomial function
xRange_x = np.linspace(min(x), max(x), len(x))
yCurve_y = polynomial_y(x)

plt.plot(xRange_x, yCurve_y, color = "b", label = f'{polynomial_y}')
plt.xlabel(r"$1/T \text{ } (K^{-1}$)", fontname = "Times New Roman", fontsize = 12)
plt.ylabel(r"$ln(K')$", fontname = "Times New Roman", fontsize = 12)
plt.title(r"Effective Rate Constant (K') Curve", fontname = "Times New Roman", fontsize = 18)
plt.legend()
plt.show()
#then get an apparent activation energy (and explain sign)
apparent_E_a = (y[1] - y[0]) / (x[1] - x[0])
print(f'4.3.2 - The apparent activation energy is {apparent_E_a}')

#4.3.3 - interpolating previous graph to T_age
lnK_Tserv = polynomial_y(T_age) #gets you an ln(K') value

#print(lnK_Tserv)

othernum = -1 * np.log(0.05)
n_avg = (n_950 + n_1000) / 2.0
t_half_Tserv = pow((num/k_950), (1.0 / n_avg))
t_almost_Tserv = pow((othernum/k_950), (1.0 / n_avg))
print(f'4.3.3 - 50% done: {t_half_Tserv} hours vs. 95% done: {t_almost_Tserv} hours')
#both fractions ended up taking less time than 950, showing T_serv is favored

