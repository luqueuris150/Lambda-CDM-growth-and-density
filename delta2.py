import numpy as np
from scipy.integrate import odeint
import matplotlib.pyplot as plt

def H(a): # Define H(a)
    return 70.0*np.sqrt(0.7 + 0.3/(a**3))
def dH(a): # Define dH/da que vamos precisar mais pra frente
    return -(70.0**2)*3.0*0.3/(2.0*H(a)*(a**4))
def delta(d, a): # Define a EDO pra integrarmos
    delt, ddelta = d
    dddelta = [ddelta, -(dH(a)/H(a) + 3.0/a)*ddelta + ((3.0*(70.0**2)*0.3)/(2.0*(H(a)**2)*(a**5)))*delt]
    return dddelta

a = np.linspace(1e-3,10.0, 1000) # Define a até aqui, pois quando z tende a -1, a tende ao infinito
d0 = [1e-5, 1e-2] # condições iniciais, lembrando de converder ddelta/dt pra ddelta/da

sol = odeint(delta, d0, a) # integra

plt.plot(a, sol[:, 0], 'b') # plota o gráfico
plt.xlabel('a')
plt.ylabel('$\\delta$')
plt.title('$\\delta$ vs a para o modelo $\\Lambda_{CDM}$')
plt.show()
