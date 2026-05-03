import numpy as np
import matplotlib.pyplot as plt


# Définition des constantes physiques 

rho = 1000  # masse volumique de l'eau en kg/m^3
k = 0.6   # conductivité thermique de l'eau en W/m*K
c = 4186   # capacité calorifique de l'eau (à 20°C) en J/K*kg
alpha = 1.43e-7
H = 1   # profondeur de la section en m
h = 0.5  # profondeur eau liquide en m
Tglace = -30  # température de la glace en °C
Tair = -20   # température de l'air en °C
hn = 5    # W/m^2*K
L = 334000  #J/kg

# Discrétisation de l'espace
Nx = 100  # nombre de pas
dx = h / Nx 
x = np.linspace(0,h,Nx+1)

# Discretisation temporelle
ti = 0  # temps initial, en secondes
tf = 30*24*3600  # temps final, en secondes
dt = 0.5* dx**2 / alpha  # condition de stabilité
Nt = int((tf-ti)/dt)  # pas de temps
t = np.linspace(ti,tf,Nt+1)


# Terme source
f = 0  # Nul pour cette question


# Initialisation de la température
T = np.ones((Nt+1,Nx+1)) * Tglace  # Matrice de température 
T[:,-1] = Tglace  # Condition limite à x = h (interface glace)

# Initialisation des profondeurs
h_t = np.zeros(Nt+1)
h_t[0] = h

for n in range(Nt):  # On parcourt chaque pas de temps
    Tn=T[n,:].copy()   # On copie le profil de température au pas de temps n

# Mise à jour des points intérieurs (i=1 à i=Nx-2)
    for i in range(1, Nx):
        T[n+1,i] = T[n,i] + alpha * (dt / dx**2) * (T[n,i+1] - 2*T[n,i] + T[n,i-1]) + dt * f
    
    # Condition à la limite x=0
    '''T[n+1,0] = (k*T[n,1] + hn*dx*Tair)/(hn*dx+k)  # dans le cas général'''
    T[n+1,0] = Tair   # d'après l'hypothèse simplificatrice'''

    # Condition à la limite x=h
    T[n+1, -1] = Tglace

    h_t[n+1] = h_t[n] - k / (rho*L) * (T[n,-1]-T[n,-2]) / dx * dt


      # Tracé des résultats

plt.figure(figsize=(8,5))

indices_x = np.linspace(0, Nx, 8, dtype=int)

t_jours = t / 86400

for i in indices_x:
    plt.plot(t_jours, T[:,i], label=f"x = {x[i]:.2f} m")

plt.xlabel("Temps t (jours)")
plt.ylabel("Température (°C)")
plt.title("Evolution de la température pour différentes profondeurs x")
plt.legend()
plt.grid()

plt.show()


# Solution analytique
T_analytique = Tair + (Tglace - Tair) * x / h

# Profil numérique au temps final
T_num = T[-1, :]

# Plot comparaison
plt.figure(figsize=(8,5))

plt.plot(x, T_num, 'o-', label='Numérique')
plt.plot(x, T_analytique, '--', label='Analytique')

plt.xlabel("Profondeur x (m)")
plt.ylabel("Température (°C)")
plt.title("Comparaison solution numérique / analytique")
plt.legend()
plt.grid()


plt.figure()

plt.plot(t/86400, h_t)

plt.xlabel("Temps (jours)")
plt.ylabel("Profondeur h (m)")
plt.title("Evolution de la profondeur du lac")
plt.grid()


plt.show()





    









