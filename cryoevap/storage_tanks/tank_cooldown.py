
"""
Yo javiera Vigueras, declaro que utilice IA para la elaboración de los codigos, debido a que en base
 a las instrucciones se menciona que "Se puede usar IA para escribir, depurar y modificar el código, 
 y para documentarlo (comentarios, docstrings e instrucciones de ejecución en
README.md)."
Por lo que me hago responsable de mi decisión, tambien estan todos los codigos en la parte de IA y 
que comprendo el codigo, y que le he pedido a la IA que me lo explicara.
"""

"""
Preenfriamiento de la pared del tanque con spray de nitrógeno.
La pared es una columna de anillos en altura (z), con temperatura uniforme en el espesor.
La clase TankCooldown2D (tank_cooldown_2d.py) hereda de esta y agrega las capas en r.

Supuestos: presión constante (venteo abierto), cilindro sin tapas, axisimetría,
líquido saturado y sin llenado (el líquido que llega al fondo no se acumula).
"""
import numpy as np
from scipy.integrate import solve_ivp
from .tank import Tank                          # clase Tank original de CryoEvap 
from ..material_tanque import Aluminium5083     # propiedades k(T), c(T) del NIST
from ..heat_transfer import BoilingCurve        # curva de ebullición (VDI H2 + Zhu)


class TankCooldown(Tank):                       # hereda de Tank para usar su geometría y sus datos
    def __init__(self, d_i, d_o, V):
        super().__init__(d_i, d_o, V, LF=0.0)   # tanque vacío al inicio (LF = 0)
        self.R = d_i / 2                        # radio interno [m]
        self.delta = (d_o - d_i) / 2            # espesor de la pared [m]
        self.H = self.l                         # altura del cilindro (Tank la calcula con V y d_i)
        self.wall = None
        self.result = None

    # divido la pared en n anillos en altura, cada uno con su área y su masa
    def set_wall(self, material=None, n_rings=120):
        self.wall = material if material is not None else Aluminium5083()
        self.N = n_rings
        self.dz = self.H / n_rings                          # alto de cada anillo [m]
        self.z = (np.arange(n_rings) + 0.5) * self.dz       # centro de cada anillo (0 = abajo)
        self.A = 2 * np.pi * self.R * self.dz               # área interna de cada anillo [m2]
        self.m_ring = self.wall.rho * 2 * np.pi * self.R * self.delta * self.dz   # masa de cada anillo [kg]

    # armo la curva de ebullición: nucleada, CHF, transición, Leidenfrost y película
    def set_boiling(self, T_MHF=150.0, K1=0.145, Kf=0.8):
        self.boiling = BoilingCurve(self.cryogen, self.H, self.wall, T_MHF=T_MHF, K1=K1, Kf=Kf)
        self.h_fg = self.boiling.h_fg                       # calor latente del N2 [J/kg]

    # datos del spray: flujo másico, fracción que se pierde (phi), modo y gas frío
    def set_spray(self, m_spray, phi=0.0, mode="film", h_vap=15.0, T_vap=None):
        self.m_spray, self.phi, self.mode = m_spray, phi, mode
        self.h_vap = h_vap                                  # convección pared seca - vapor frío (Zhu ATE 130, Ec. 14)
        self.T_vap = self.cryogen.T_sat if T_vap is None else T_vap   # el vapor está a T_sat
        self.Q_max = (1 - phi) * m_spray * self.h_fg        # límite de energía del spray: m h_fg [W]

    # condición de borde de la cara interna: q_in = f q_b(T) + (1 - f) h_v (T - T_sat)
    def q_inner(self, T):
        """q_in por anillo [W/m2], estado (0 seco, 1 mojado, 2 parcial), líquido al fondo [kg/s]."""
        q_b = self.boiling.q(T - self.cryogen.T_sat)       # flujo de la curva de ebullición con dT = T - T_sat
        ones = np.ones(self.N, int)
        if self.mode == "uniform":
            # modo alternativo de la charla relámpago 2 (no se usa en la entrega final):
            # todo el spray se reparte igual en la pared, sin superar m h_fg
            Q = np.sum(q_b * self.A)
            if Q > self.Q_max:
                q_b = q_b * (self.Q_max / Q)
            return q_b, ones, 0.0
        if self.mode == "film":
            # modo película: el líquido entra arriba y escurre anillo por anillo hacia abajo
            q = np.empty(self.N)
            state = np.zeros(self.N, int)
            W = (1 - self.phi) * self.m_spray                    # líquido que entra arriba [kg/s]
            h_vap = self.h_vap if self.m_spray > 0 else 0.0      # sin spray no hay vapor frío
            q_vap = h_vap * (T - self.T_vap)                     # calor que se lleva el vapor en zona seca [W/m2]
            for i in range(self.N - 1, -1, -1):                  # recorro de arriba hacia abajo
                need = q_b[i] * self.A / self.h_fg               # líquido que necesita el anillo para ebullir [kg/s]
                if W >= need:
                    # alcanza el líquido: anillo mojado (f = 1), q_in = q_b, y baja lo que sobra
                    q[i], W, state[i] = q_b[i], W - need, 1
                elif W > 0:
                    # alcanza solo una parte: f = W/need, el resto del anillo queda con vapor
                    f = W / need
                    q[i], W, state[i] = f * q_b[i] + (1 - f) * q_vap[i], 0.0, 2
                else:
                    # ya no queda líquido: anillo seco (f = 0), solo convección con el vapor
                    q[i] = q_vap[i]
            return q, state, W
        raise ValueError(f"modo desconocido: {self.mode}")

    # balance de energía de cada anillo (modelo de la charla relámpago 2, solo en z)
    def sys_wall(self, t, y):
        N = self.N
        T = y[:N]                                          # temperatura de cada anillo
        k = self.wall.k(T)                                 # k(T) del NIST
        k_face = 0.5 * (k[1:] + k[:-1])                    # k en la frontera entre anillos (promedio)
        flux = k_face * (T[1:] - T[:-1]) / self.dz         # Fourier: >0 si el calor baja del anillo i+1 al i
        cond = np.zeros(N)
        cond[:-1] += flux
        cond[1:] -= flux                                   # extremos: un solo vecino (aislados, dT/dz = 0)
        q_in, _, _ = self.q_inner(T)                       # cara interna: ebullición + vapor
        q_out = self.U_V * (self.T_air - T)                # cara externa: h_o (T_aire - T)
        dTdt = (self.delta * cond / self.dz - q_in + q_out) / (self.wall.rho * self.wall.c(T) * self.delta)
        # además de dT/dt, acumulo el calor que entra por cada cara (para el balance de energía)
        return np.concatenate([dTdt, [np.sum(q_in * self.A), np.sum(q_out * self.A)]])

    def cooldown(self, t_f, T0=None, n_out=None, max_step=0.5):
        """Simula el preenfriamiento hasta t_f [s] con RK45 (modelo de la charla relámpago 2)."""
        T0 = self.T_air if T0 is None else T0              # la pared parte a temperatura ambiente
        n_out = int(t_f) + 1 if n_out is None else n_out
        y0 = np.concatenate([np.full(self.N, T0), [0.0, 0.0]])
        t_eval = np.linspace(0, t_f, n_out)
        sol = solve_ivp(self.sys_wall, (0, t_f), y0, method="RK45", t_eval=t_eval,
                        max_step=max_step, rtol=1e-6, atol=1e-8)
        if not sol.success:
            raise RuntimeError(sol.message)
        self.result = {"t": sol.t, "T_w": sol.y[:self.N].T,
                       "E_in": sol.y[self.N], "E_out": sol.y[self.N + 1]}
        return self.result

    # entalpía total de la pared [J], con h(T) del aluminio (integral de c(T))
    def wall_energy(self, T):
        return np.sum(self.m_ring * self.wall.h(T))

    def energy_error(self):
        """Verificación: el cambio de energía de la pared debe ser igual al calor que entró
        por la cara externa menos el que salió por la interna. Devuelve el error relativo."""
        r = self.result
        dE = self.wall_energy(r["T_w"][-1]) - self.wall_energy(r["T_w"][0])
        dE_faces = r["E_out"][-1] - r["E_in"][-1]
        scale = max(abs(r["E_in"][-1]), abs(r["E_out"][-1]), abs(dE), 1e-12)
        return abs(dE - dE_faces) / scale

    def time_to(self, T_target=90.0):
        """Tiempo en que toda la pared baja de T_target [s] (NaN si no llega)."""
        r = self.result
        idx = np.where(r["T_w"].max(axis=1) <= T_target)[0]
        return r["t"][idx[0]] if len(idx) else np.nan

    def min_cooldown_time(self, T0=None, T_end=None):
        """Tiempo mínimo si todo el spray se evaporara sobre la pared [s] (charla relámpago 2,
        no se usa en los resultados finales): energía de la pared / (m h_fg)."""
        T0 = self.T_air if T0 is None else T0
        T_end = self.cryogen.T_sat if T_end is None else T_end
        E = self.m_ring * self.N * (self.wall.h(T0) - self.wall.h(T_end))
        return E / self.Q_max