#Sonny Maiorino
#11/29/26
#EMA 4307 - Kinetics of Materials
#4.2.3 - Nucleation of Gamma'

#import libraries
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from scipy.interpolate import interp1d #interpolates 1-dimensional data


T_e = 1155 + 273 #one of the key constants (in Kelvin)

def nucRate(T):
    Q_Al = 270000 #units: J/mol
    k_B = 1.381e-23 #units: J/K (Boltzmann's const)
    R = 8.314 #units: J/(mol*K)
    G_star = calcG_Star(T) #calls BELOW function
    term1 = (-1.0 * G_star) / (k_B * T)
    term2 = (-1.0 * Q_Al) / (R * T)
    #previously tried to return pow(term1 + term2, -1)
    return term1 + term2  #output: ln(I/I_0)

def calcG_Star(temp):
    pi = np.pi
    delta_H_v = 2e8 #units: J/m^3
    gamma_s = 0.020 #units: J/m^2
    delta_T = T_e - temp
    num = 16 * pi * pow(gamma_s, 3) * pow(T_e, 2)
    denom = 3 * pow(delta_H_v, 2) * pow(delta_T, 2)
    return (float) (num) / denom

#4.2.1 - finding G_star vals

#set up graph below
numDataPoints = 1000
T_data = np.arange((T_e - 600), (T_e - 10) + 1, 1) #Domain: [828, 1418]
#For some reason, arange works but not linspace (linspace only gave e-20 answers when that's wrong)
#gammaVals = calcG_Star(T_data)
#print(gammaVals) #wanted to use a breakpoint here but nothing showed up

#y_data = nucRate(pow(T_data, -1))   #values of ln(I/I_0)
y_data = nucRate(T_data) 
#alt_y_data = np.exp(nucRate(T_data))
#NOT ALLOWED TO DO INTEGER TO NEGATIVE POWERS ---> new_T_data = np.pow(T_data, -1) #pow(T_data, -1)
toFloat = T_data.astype(float)
new_T_data = np.pow(toFloat, -1)
new_y_data = -1 * pow(y_data, -1)
#print(y_data)
#plotting inverse: y_data = nucRate(pow(T_data, -1))

#df = pd.DataFrame(T_data, y_data)
#print(df)

#setting graph styles
sns.set_style("darkgrid")
sns.set_theme("paper")
sns.set_palette("bright")

#graphing data
fig, ax = plt.subplots()
ax.plot(T_data, y_data, "g")
#ax.scatter(T_data, alt_y_data)
#lineplot = ax.plot(xRange, yCurve, label=f'{polynomial}')
#plt.legend()
ax.set_xlabel(r"$T \text{ } (K)$", fontname = "Times New Roman", fontsize = 12)
#r'string' to make a RAW string, then can use LaTeX (tysm https://stackoverflow.com/questions/13338550/typing-greek-letters-etc-in-plots)
ax.set_ylabel(r"$ln(I / I_0)$", fontname = "Times New Roman", fontsize = 12)
ax.set_title(r"Nucleation Rate of $\gamma$'", fontname = "Times New Roman", fontsize = 18)
plt.show()

#Figuring out NOSE temperature (T_N) where I at a max
I_high = np.max(y_data)
index = np.where(y_data == I_high) #the INDEX relates x and y axes
print(index)
T_N = T_data[index[0]]
print(f'{I_high} is at {T_N} K (aka {T_N - 273} C)')

