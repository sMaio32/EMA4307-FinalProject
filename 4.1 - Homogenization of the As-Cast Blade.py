#Sonny Maiorino
#11/14/26 - 11/15/26
#EMA 4307 - Kinetics of Materials
#4.1 - Homogenization of the As-Cast Blade

#import libraries
import numpy as np

#consts
WAVELENGTH = 220E-6 #units: m (from um)
l = (float) (WAVELENGTH) / 2
D_0W = 1.1E-4 #units: m^2/s
R = 8.314 #units: J / (mol * K)

#equations
def sigma(t):
    return np.exp(-t/tau)

def tau(l_0, D):
    return (l_0**2) / ((np.pi**2) * D)

def D(QW, T): #units: m^2/s
    return D_0W*np.exp(-QW / (R*T))


#4.1.1 - finding D_w
D_W_Th = D(285000, 1528) #units: m^2 / s
print(f"4.1.1 for Th: {D_W_Th} m^2 / s")

D_W_1200 = D(285000, 1473) #units: m^2 / s
print(f"4.1.1 for 1200: {D_W_1200} m^2 / s")

#4.1.2 - time to reach sigma(t) = 0.01 @ Th
def t_fromSigma(l_0, DforT, sig):
    return -1*tau(l_0, DforT)*np.log(sig)
t_Th = t_fromSigma(l, D_W_Th, 0.01) #units: s
print(f"4.1.2 time: {t_Th / 3600} hrs")

#4.1.3 - diffusion distances
diffDist = np.sqrt(D_W_Th * t_Th) #units: m
ratio = (float) (l) / diffDist #unitless
print(f"4.3.1 diff dist (m): {diffDist}")
print(f"4.3.2 ratio: {ratio}")

#4.1.4 - time for 1200 C
t_1200 = t_fromSigma(l, D_W_1200, 0.01)
print(f"4.4.1 time for 1200 (s): {t_1200}")

#4.1.5 - homo time with different WAVELENGTH = 0.8
WAVELENGTH_NEW = 0.8E-6 #units: m (from um)
l_new = (float) (WAVELENGTH_NEW) / 2
t_newWave = t_fromSigma(l_new, D_W_Th, 0.01) #units: s
print(f"4.1.5 time: {t_newWave / 3600} hrs")

