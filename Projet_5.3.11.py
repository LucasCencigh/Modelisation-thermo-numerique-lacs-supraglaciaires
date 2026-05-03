import numpy as np
import matplotlib.pyplot as plt


# Définition des constantes physiques

rho = 1000
k = 0.6
alpha = 1.43e-7
h0 = 0.5

Tglace = -30
Tair = -20
L = 334000

ti = 0
tf = 7*24*3600  

Nx_values = [5,10,20,50]

plt.figure(figsize=(8,5))


# Boucle sur les maillages

for Nx in Nx_values:

    dx = h0 / Nx
    dt = 0.4 * dx**2 / alpha
    Nt = int((tf-ti)/dt)

    t = np.linspace(ti, tf, Nt+1)

    T = np.ones((Nt+1, Nx+1)) * Tglace
    h_t = np.zeros(Nt+1)
    h_t[0] = h0

    # Simulation
    for n in range(Nt):

        for i in range(1, Nx):
            T[n+1,i] = T[n,i] + alpha*(dt/dx**2)*(T[n,i+1] - 2*T[n,i] + T[n,i-1])

        # Conditions aux limites
        T[n+1,0] = Tair
        T[n+1,-1] = Tglace

        # évolution de h
        h_t[n+1] = h_t[n] - (k/(rho*L)) * (T[n,-1] - T[n,-2]) / dx *dt


    plt.plot(t/86400, h_t, label=f"Nx = {Nx}")


# Graphique final

plt.xlabel("Temps (jours)")
plt.ylabel("Profondeur h (m)")
plt.title("Influence du maillage sur h(t)")
plt.legend()
plt.grid()
plt.tight_layout()

plt.show()