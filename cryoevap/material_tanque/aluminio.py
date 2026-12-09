"""
Propiedades de la pared del tanque.

Aluminio 5083: conductividad k(T) y calor específico c(T) según los ajustes del
NIST (Cryogenic Material Properties, válidos de 4 a 300 K):
    log10(y) = a + b*log10(T) + c*log10(T)^2 + ... + i*log10(T)^8
Densidad constante 
"""
#Codigo nuevo en el cual defino la clase de aluminio 5083 y sus propiedades termicas, como la conductividad, calor especifico y entalpia.
#para esto utilizo los coeficientes de NIST para calcular estas propiedades en el rango de temperatura de 4 a 300 K.


import numpy as np #para resolver operaciones matematicas


class Aluminium5083: #defino la clase para que contenga el codigo relacionadoal aluminio y sus propiedades
    name = "Aluminium 5083"
    rho = 2660.0  # kg/m3 , de la ficha tecnica del aluminio 5083
    _coef_k = [-0.90933, 5.751, -11.112, 13.612, -9.3977, 3.6873, -0.77295, 0.067336, 0.0]#datos sacados del NIST para la conductividad termica
    _coef_c = [46.6467, -314.292, 866.662, -1298.3, 1162.27, -637.795, 210.351, -38.3094, 2.96344]#datos sacados del NIST para el calor especifico

    def __init__(self):
        self._T_tab = np.linspace(4.0, 300.0, 100) #con esto se crea una lista de 100 temperaturas entre 4 y 300°K
        c = self.c(self._T_tab) #calcula el calor especifico para cada temperatura
        self._h_tab = np.concatenate([[0.0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(self._T_tab))]) #aqui calcula la entalpia inietgrando con la regla del trapecio, 
    
    @staticmethod
    def _nist(coef, T): #evalua la formula del NIST para calcular la conductividad y el calor especifico en funcion de la temperatura
        T = np.clip(np.asarray(T, dtype=float), 4.0, 300.0)# convierte la temperatura en un numero decimal, usa el rango de 4 a 300 K, que sale del NIST, para que no se salga de ese rango y no de error
        x = np.log10(T) #Calcula el logaritmo en base 10 de la temperatura
        return 10.0 ** sum(a * x**i for i, a in enumerate(coef)) #suma el polinomio 

    def k(self, T): #esta función calcula la conductividad termica en funcion de la temperatura, utilizando los coeficientes del NIST
        """Conductividad térmica [W/(m K)]."""
        return self._nist(self._coef_k, T)

    def c(self, T): #esta función calcula el calor especifico en funcion de la temperatura, utilizando los coeficientes del NIST
        """Calor específico [J/(kg K)]."""
        return self._nist(self._coef_c, T)

    def h(self, T): #esta función calcula la entalpia en funcion de la temperatura, utilizando los coeficientes del NIST
        """Entalpía específica [J/kg] referida a 4 K."""
        return np.interp(T, self._T_tab, self._h_tab)

    def effusivity(self, T=293.0): #esta función calcula la efusividad en funcion de la temperatura, utilizando los coeficientes del NIST
        """Efusividad b = (k rho c)^0.5 [W s^0.5/(m2 K)]."""
        return float(np.sqrt(self.k(T) * self.rho * self.c(T))) #se calcula con la ecuación 9b de la pagina 770 del libro 
        #la calculo pq se usa en la ebullición nucleada.