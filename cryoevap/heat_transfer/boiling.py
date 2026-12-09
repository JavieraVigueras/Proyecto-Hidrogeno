"""
Yo javiera Vigueras, declaro que utilice IA para la elaboración de los codigos, debido a que en base
 a las instrucciones se menciona que "Se puede usar IA para escribir, depurar y modificar el código, 
 y para documentarlo (comentarios, docstrings e instrucciones de ejecución en
README.md)."
Por lo que me hago responsable de mi decisión, tambien estan todos los codigos en la parte de IA y 
que comprendo en gran parte cada linea del codigo, aunque hay algunas que no comprendo del todo, 
pero asumo mi responsabilidad al 100% y reflejo que mi comprensión no es del 100% completa, 
pero si de un 80% aproximadamente. 
"""



import numpy as np
import CoolProp.CoolProp as CP

G = 9.81 #gravedad de nuevo 
Q0 = 20.0e3            # W/m2, flujo de referencia (VDI H2)
B_COPPER = 35.35e3     # W s^0.5/(m2 K), efusividad del cobre (VDI H2, Tabla 3)
# alpha_0 experimental sobre cobre a p* = 0,1 y q0 = 20 kW/m2 (VDI H2, Tabla 1) SE HACE LA CORRECCIÖN
ALPHA0_TABLE1 = {"nitrogen": 10.0e3, "oxygen": 9.5e3, "argon": 8.2e3,
                 "neon": 20.0e3, "hydrogen": 24.0e3}


class BoilingCurve:
    def __init__(self, cryogen, H, wall, T_MHF=150.0, K1=0.145, Kf=0.8, Ra=0.4, n_table=3000):
        """
        cryogen: objeto Cryogen de CryoEvap (con set_coolprops ya llamado)
        H: altura de la pared [m] (longitud característica de Bromley para pared vertical)
        wall: material de la pared (por ejemplo Aluminium5083())
        """
        self.fluid = cryogen.name
        self.P = cryogen.P
        self.T_sat = cryogen.T_sat
        self.rho_l = cryogen.rho_L
        self.rho_v_sat = cryogen.rho_V
        self.h_l = cryogen.h_L
        self.h_fg = cryogen.h_V - cryogen.h_L
        self.sigma = CP.PropsSI("surface_tension", "P", self.P, "Q", 0, self.fluid)
        self.p_red = self.P / CP.PropsSI("Pcrit", self.fluid)
        self.H, self.Kf, self.K1 = H, Kf, K1
        self.wall = wall

        # Nucleada calculada con VDI capitulo H2 Ec. (5
        key = self.fluid.lower()
        if key not in ALPHA0_TABLE1:
            raise ValueError("alpha_0 (VDI H2, Tabla 1) solo cargado para criógenos")
        ps = self.p_red
        self.n = 0.9 - 0.3 * ps**0.3#formula pagina 764 figura 8, para N2
        self.F_p = 1.2 * ps**0.27 + (2.5 + 1.0 / (1.0 - ps)) * ps #formula pagina 764 figura 8, para N2
        self.F_WR = (Ra / 0.4) ** (2.0 / 15.0) # corrección por rugosidad p.769 
        self.F_WM = (wall.effusivity(293.0) / B_COPPER) ** 0.5 # corrección por materail de cobre a aluminio pagina 764 tambien
        # alpha = C q^n y q = alpha dT  =>  q = (C dT)^(1/(1-n))   (VDI H2, Ejemplo 1)
        self.C_nb = ALPHA0_TABLE1[key] * self.F_p * self.F_WR * self.F_WM / Q0**self.n #resume para reemplzar despues

        # Flujo crítico calculado con VDI capitulo H2 Ec. (26)
        rv = self.rho_v_sat
        self.q_CHF = K1 * self.h_fg * rv**0.5 * (self.sigma * (self.rho_l - rv) * G) ** 0.25
        self.dT_CHF = self.q_CHF ** (1.0 - self.n) / self.C_nb

        #Leidenfrost
        self.dT_MHF = T_MHF - self.T_sat
        self.q_MHF = self.q_film(self.dT_MHF)
        if not self.dT_CHF < self.dT_MHF:
            raise ValueError("dT_CHF debe ser menor que dT_MHF")

        # Tabla para interpolar rápido
        self._dT = np.concatenate([np.linspace(0, self.dT_MHF, n_table // 2),
                                   np.linspace(self.dT_MHF, 240.0, n_table // 2)[1:]])
        self._q = np.array([self._q_exact(d) for d in self._dT])

    #tramos
    def q_nucleate(self, dT):# a partir de la ecuación 5 del VDI H2, se calcula el flujo de calor en la ebullición nucleada
        return (self.C_nb * dT) ** (1.0 / (1.0 - self.n))

    def alpha_film(self, dT): #a partir de la ecuación 31 del VDI H2, se calcula el coeficiente de transferencia de calor en la ebullición por película
        """Bromley, VDI H2 Ec. (31); propiedades del vapor a T_m = (T_w + T_sat)/2."""
        T_m = self.T_sat + 0.5 * dT
        k_v = CP.PropsSI("L", "T", T_m, "P", self.P, self.fluid) #es a Tm debido a que asi lo menciona VDI H2, Ec. (31)
        rho_v = CP.PropsSI("D", "T", T_m, "P", self.P, self.fluid)#es a Tm debido a que asi lo menciona VDI H2, Ec. (31)
        mu_v = CP.PropsSI("V", "T", T_m, "P", self.P, self.fluid)#es a Tm debido a que asi lo menciona VDI H2, Ec. (31)
        h_v = CP.PropsSI("H", "T", T_m, "P", self.P, self.fluid)#es a Tm debido a que asi lo menciona VDI H2, Ec. (31)
        dh, drho = h_v - self.h_l, self.rho_l - rho_v #aqui se calcula la diferencia de entalpia y densidad entre el vapor y el liquido, que es lo que se necesita para la ecuación 31 del VDI H2
        return self.Kf * (self.H * dT) ** -0.25 * (k_v**3 * rho_v * dh * drho * G / mu_v) ** 0.25 #resuleve la ecuación 31 del VDI H2, que es la que da el coeficiente de transferencia de calor en la ebullición por película

    def q_film(self, dT):#aqui se calcula el flujo de calor en la ebullición por película, que es el producto del coeficiente de transferencia de calor y la diferencia de temperatura
        return self.alpha_film(dT) * dT

    def q_transition(self, dT):#aqui se calcula el flujo de calor en la ebullición en transición, que es una interpolación lineal entre el flujo de calor en la ebullición nucleada y el flujo de calor en la ebullición por película
        slope = (self.q_CHF - self.q_MHF) / (self.dT_MHF - self.dT_CHF) #se obtiene del paper de ZHu la del otro metodo
        return self.q_CHF - slope * (dT - self.dT_CHF)

    def _q_exact(self, dT):#aqui va viendo en que tramo de la curva de ebullición se encuentra la diferencia de temperatura y llama a la función correspondiente para calcular el flujo de calor
        if dT <= 0:# como si es de temperatura negativa, no hay ebullición, entonces el flujo de calor es cero
            return 0.0
        if dT <= self.dT_CHF:# si la diferencia de temperatura es menor que la diferencia de temperatura crítica, se encuentra en el tramo de ebullición nucleada
            return self.q_nucleate(dT)
        if dT < self.dT_MHF:# si la diferencia de temperatura es menor que la diferencia de temperatura de Leidenfrost, se encuentra en el tramo de ebullición en transición, aqui considero que la diferencia de temperatura de Leidenfrost es 150 K, que es lo que se menciona en el paper de ZHu del spray
            return self.q_transition(dT)
        return self.q_film(dT)#si la diferencia de temperatura es mayor que la diferencia de temperatura de Leidenfrost, se encuentra en el tramo de ebullición por película

    def q(self, dT): #aqui se calcula el flujo de calor en la pared hacia el criógeno, que es el flujo de calor que se obtiene de la curva de ebullición, si la diferencia de temperatura es menor o igual a cero, entonces no hay ebullición y el flujo de calor es cero
        """Flujo de calor pared -> criógeno [W/m2]; 0 si dT <= 0."""
        dT = np.asarray(dT, dtype=float)
        return np.where(dT > 0, np.interp(dT, self._dT, self._q), 0.0)

    def regime(self, dT): #aqui se determina en que tramo de la curva de ebullición se encuentra la diferencia de temperatura, si es menor o igual a cero, entonces no hay ebullición, si es menor o igual a la diferencia de temperatura crítica, entonces se encuentra en el tramo de ebullición nucleada, si es menor que la diferencia de temperatura de Leidenfrost, entonces se encuentra en el tramo de ebullición en transición, y si es mayor o igual a la diferencia de temperatura de Leidenfrost, entonces se encuentra en el tramo de ebullición por película
        if dT <= 0:
            return "sin ebullición"
        if dT <= self.dT_CHF:
            return "nucleada"
        if dT < self.dT_MHF:
            return "transición"
        return "película"

    def leidenfrost_kalinin(self, T_wall_props=293.0):#quizas borrarla pqq solo compara
        """Temperatura de Leidenfrost según Kalinin, VDI H3.6 Ec. (50) [K] (para sensibilidad)."""
        cp_l = CP.PropsSI("C", "P", self.P, "Q", 0, self.fluid)
        k_l = CP.PropsSI("L", "P", self.P, "Q", 0, self.fluid)
        T_c = CP.PropsSI("Tcrit", self.fluid)
        r = (k_l * self.rho_l * cp_l) / self.wall.effusivity(T_wall_props) ** 2
        return self.T_sat + (T_c - self.T_sat) * 1.65 * (0.1 + 1.5 * r**0.25 + 0.6 * r)

    def summary(self):
        return {"T_sat [K]": self.T_sat, "p*": self.p_red, "h_fg [kJ/kg]": self.h_fg / 1e3,
                "n": self.n, "F(p*)": self.F_p, "F_WM": self.F_WM,
                "q_CHF [kW/m2]": self.q_CHF / 1e3, "dT_CHF [K]": self.dT_CHF,
                "q_MHF [kW/m2]": self.q_MHF / 1e3, "dT_MHF [K]": self.dT_MHF}