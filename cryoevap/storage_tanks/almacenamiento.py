"""
Yo javiera Vigueras, declaro que utilice IA para la elaboración de los codigos, debido a que en base
 a las instrucciones se menciona que "Se puede usar IA para escribir, depurar y modificar el código, 
 y para documentarlo (comentarios, docstrings e instrucciones de ejecución en
README.md)."
Por lo que me hago responsable de mi decisión, tambien estan todos los codigos en la parte de IA y 
que comprendo el codigo, y que le he pedido a la IA que me lo explicara.
"""

"""
Etapa 2: almacenamiento del N2 con CryoEvap (entrega final).

Uso la clase Tank de CryoEvap (Huerta y Vesovic) sin modificarla: solo le doy los datos
del tanque de Zhu y de la pared de aluminio, lo lleno de N2 líquido y simulo cuánto se
evapora.

- Caso base (sin preenfriamiento): la pared parte a temperatura ambiente (T_init = True),
  así su calor entra al líquido al inicio (la "entrada de calor inicial" de CryoEvap).
- Caso nuevo (con preenfriamiento): la pared parte a la temperatura que dejó el spray
  (resultado de la etapa 1, tank_cooldown_2d.py).

Supuestos de esta etapa (S1-S7):
- S1. Misma pared de aluminio 5083 y mismo espesor que en la etapa 1. CryoEvap usa k y c
      constantes, así que los evalúo con el NIST a la temperatura media (T_aire + T_sat)/2.
- S2. h_L (pared -> líquido) constante = Bromley (VDI H2, Ec. 31) con la pared a T_aire.
- S3. Cara externa: convección natural h_o (VDI F2), igual que en la etapa 1.
      U_L = U_V = h_o porque el tanque no tiene aislación.
- S4. Fondo y techo aislados (Q_b = 0, Q_roof = 0), igual que los extremos de la etapa 1.
- S5. Llenado inicial LF = 0,97 (valor por defecto de CryoEvap) y presión de 1 atm.
- S6. Malla de CryoEvap: 5 nodos en la pared (r) y 100 en el vapor (z). Con 3 nodos en r
      (el valor por defecto) sys_wall de CryoEvap no corre, porque usa 4 nodos en el borde.
- S7. El vapor parte uniforme a T_sat (ver evaporate_bdf).
"""
import warnings
import numpy as np
from scipy.integrate import solve_ivp
from .tank import Tank                                   # clase original de CryoEvap
from ..cryogens import Cryogen
from ..material_tanque import Aluminium5083
from ..heat_transfer import BoilingCurve
from ..heat_transfer.conveccion import h_natural_convection


def create_storage_tank(delta=0.010, material=None, T_wall0=None, LF=0.97, h_L=None,
                        h_o=None, T_air=298.15, P=101325.0, n_r=5, n_z=100,
                        d_i=0.400, H=0.600):
    """Tanque de Zhu en CryoEvap, lleno de N2 líquido.

    T_wall0 = None  -> caso base: pared a T_air al inicio (T_init = True).
    T_wall0 = valor -> caso nuevo: pared a T_wall0 [K] al inicio (pared ya preenfriada).
    """
    wall = material if material is not None else Aluminium5083()
    d_o = d_i + 2 * delta                       # diámetro externo con la pared de 10 mm
    V = np.pi * d_i**2 / 4 * H                  # volumen interno del cilindro [m3]

    tank = Tank(d_i, d_o, V, LF=LF)             # tanque de CryoEvap con 97 % de líquido
    tank.r_grid = np.linspace(0, 1, n_r)        # nodos en el espesor de la pared (S6)
    tank.z_grid = np.linspace(0, 1, n_z)        # nodos en el vapor (S6)
    tank.cryogen = Cryogen(name="nitrogen")
    tank.cryogen.set_coolprops(P)               # propiedades del N2 saturado a 1 atm
    T_sat = tank.cryogen.T_sat

    # S1: CryoEvap necesita k y c constantes -> los evalúo con el NIST a la temperatura media
    T_m = 0.5 * (T_air + T_sat)
    k_w, cp_w = float(wall.k(T_m)), float(wall.c(T_m))

    # S2: coeficiente pared -> líquido con Bromley (la misma curva de ebullición de la etapa 1)
    if h_L is None:
        h_L = BoilingCurve(tank.cryogen, H, wall).alpha_film(T_air - T_sat)

    # S3: coeficiente aire -> pared con convección natural (VDI F2), igual que en la etapa 1
    if h_o is None:
        h_o = h_natural_convection(T_m, T_air, H, d_o)

    # le paso todo a CryoEvap; T_init = True solo en el caso base (pared tibia al inicio)
    tank.set_HeatTransProps(U_L=h_o, U_V=h_o, T_air=T_air, Q_b_fixed=0.0, Q_roof=0.0,
                            k_w=k_w, rho_w=wall.rho, cp_w=cp_w, h_L=h_L,
                            T_init=(T_wall0 is None))
    if T_wall0 is not None:
        # caso nuevo: la pared parte uniforme a la temperatura que dejó el spray (80,8 K)
        tank.T_w = np.full(n_r, float(T_wall0))
    # temperatura del aire constante (sin ciclo día/noche) y convección externa h_o
    tank.set_EnvironmentalProps(T_avg_day=T_air, T_range_day=0.0, h_env=h_o)

    # guardo los datos para escribirlos en la tabla 1
    tank.info = {"k_w": k_w, "cp_w": cp_w, "rho_w": wall.rho, "h_L": h_L, "h_o": h_o,
                 "T_sat": T_sat, "T_wall0": T_air if T_wall0 is None else T_wall0,
                 "m_L0": tank.cryogen.rho_L * V * LF}
    return tank


def evaporate_bdf(tank, t_f, rtol=1e-6, atol=1e-6):
    """Hace lo mismo que Tank.evaporate de CryoEvap (mismas ecuaciones, Tank.sys_isobaric),
    pero integrado con BDF. Al final llama a tank._reconstruct() de CryoEvap para calcular
    los calores y volúmenes, igual que evaporate."""
    zg, rg = tank.z_grid, tank.r_grid
    tank.cryogen.T_V = tank.cryogen.T_V * np.ones(len(zg))
    t_eval = np.arange(0, t_f + 1, tank.time_interval)      # tiempos en que guardo resultados
    VL_0 = tank.V * tank.LF                                 # volumen inicial de líquido
    # vapor inicial uniforme a T_sat (S7). Tank.evaporate calcula el nodo del techo con una
    # fórmula de borde tipo Robin; con U_V = h_o y pocos nodos esa fórmula da miles de K, sin
    # sentido físico. Como el techo está aislado, dejo todo el vapor en T_sat.
    Tv_0 = np.ones(len(zg)) * tank.cryogen.T_sat
    # temperatura inicial de la pared: igual que en Tank.evaporate de CryoEvap
    Tw_0 = np.ones(len(rg)) * tank.T_w[0]
    dr = (rg[1] - rg[0]) * (tank.d_o - tank.d_i) * 0.5
    kk = tank.k_w / (2 * dr)
    Tw_0[0] = (tank.H_L * Tv_0[0] + Tw_0[1] * 4 * kk - Tw_0[2] * kk) / (3 * kk + tank.H_L)
    Tw_0[-1] = (tank.h_env * tank.T_env(0) + Tw_0[-2] * 4 * kk - Tw_0[-3] * kk) / (3 * kk + tank.h_env)
    IC = np.concatenate([[VL_0], Tv_0, Tw_0])               # condición inicial: [V_L, T_vapor, T_pared]
    n_z = len(zg)

    def fun(t, y):
        # CryoEvap guarda en el tanque la última temperatura de pared y de vapor que calculó
        # y la usa en la evaluación siguiente. Para que cada evaluación dependa solo de y
        # (lo necesita BDF), antes de llamar a sys_isobaric actualizo esos estados con el
        # mismo y. Paso copias porque sys_wall de CryoEvap modifica lo que recibe.
        y = y.copy()
        tank.LF = y[0] / tank.V
        tank.sys_temperature(t, y[1:n_z + 1].copy())
        tank.sys_wall(t, y[1:].copy())
        return tank.sys_isobaric(t, y)                      # ecuaciones originales de CryoEvap
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sol = solve_ivp(fun, (0, t_f), IC, t_eval=t_eval, method="BDF", rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    tank.sol = sol
    tank._reconstruct()                                     # CryoEvap calcula V_L, calores, etc.


def simulate_storage(tank, t_f=3600.0, dt_out=10.0):
    """Simula el almacenamiento con evaporate_bdf (ecuaciones de CryoEvap) y devuelve el N2 perdido.

    Devuelve un diccionario con:
      t      : tiempo desde el llenado [s]
      m_lost : N2 evaporado acumulado [kg] = rho_L (V_L(0) - V_L(t))
      rate   : tasa de evaporación [kg/h]
      Tw     : temperatura media de la pared [K]
      Q_tot  : calor total que llega al líquido [W] (reconstruido por CryoEvap)
    """
    tank.time_interval = dt_out                             # guardo un resultado cada 10 s
    evaporate_bdf(tank, t_f)
    t = tank.data["Time"]
    # N2 perdido = masa de líquido que desapareció: rho_L (V_L inicial - V_L actual)
    m_lost = tank.cryogen.rho_L * (tank.data["V_L"][0] - tank.data["V_L"])
    rate = np.gradient(m_lost, t) * 3600.0                  # derivada en el tiempo, pasada a kg/h
    return {"t": t, "m_lost": m_lost, "rate": rate, "Tw": tank.data["Tw_avg"],
            "Q_tot": tank.data["Q_tot"], "nfev": tank.sol.nfev}