"""
Yo javiera Vigueras, declaro que utilice IA para la elaboración de los codigos, debido a que en base
 a las instrucciones se menciona que "Se puede usar IA para escribir, depurar y modificar el código, 
 y para documentarlo (comentarios, docstrings e instrucciones de ejecución en
README.md)."
Por lo que me hago responsable de mi decisión, tambien estan todos los codigos en la parte de IA y 
que comprendo el codigo, y que le he pedido a la IA que me lo explicara.
"""


"""
Preenfriamiento con spray con la pared resuelta
en altura (z) y en el espesor (r).

Ecuación de la pared (modelo.md):
    rho c(T) dT/dt = (1/r) d/dr( r k(T) dT/dr ) + d/dz( k(T) dT/dz )

En la charla relámpago 2 (tank_cooldown.py) la pared era solo una columna de anillos en z.
Aquí cada anillo se divide además en capas en el espesor

Condiciones de borde: las mismas de la charla relámpago 2 (extremos aislados, h_o afuera,
curva de ebullición + spray adentro).
"""
import warnings
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import lil_matrix
from .tank_cooldown import TankCooldown        # reutilizo todo lo del CR2 (curva, spray, q_inner)
from ..material_tanque import Aluminium5083


class TankCooldown2D(TankCooldown):

    def set_wall(self, material=None, n_rings=120, n_layers=10):
        """Malla de la pared: n_rings anillos en z y n_layers capas en r."""
        self.wall = material if material is not None else Aluminium5083()
        self.N, self.Nr = n_rings, n_layers
        self.dz = self.H / n_rings                              # alto de cada anillo [m]
        self.z = (np.arange(n_rings) + 0.5) * self.dz           # centro de cada anillo (0 = abajo)
        self.r_f = self.R + self.delta * np.linspace(0, 1, n_layers + 1)   # radios de los bordes de las capas
        self.r_c = 0.5 * (self.r_f[1:] + self.r_f[:-1])         # radio del centro de cada capa
        self.A = 2 * np.pi * self.R * self.dz                   # área interna de un anillo (la usa q_inner)
        self.A_out = 2 * np.pi * self.r_f[-1] * self.dz         # área externa de un anillo
        self.A_z = np.pi * (self.r_f[1:]**2 - self.r_f[:-1]**2)  # área de la corona de cada capa (para conducción en z)
        self.vol = self.A_z * self.dz                           # volumen de cada celda [m3]
        self.m_cell = self.wall.rho * self.vol                  # masa de cada celda [kg]
        self.m_ring = self.m_cell.sum()                         # masa de un anillo completo [kg]
        # factor geométrico de la conducción radial entre las capas j y j+1:
        # resistencia de una cáscara cilíndrica, 2 pi dz / ln(r_j+1 / r_j) (VDI E1, p. 617)
        self.G_r = 2 * np.pi * self.dz / np.log(self.r_c[1:] / self.r_c[:-1])

    def sys_wall(self, t, y):
        N, Nr = self.N, self.Nr
        T = y[:N * Nr].reshape(N, Nr)                           # T[i, j]: anillo i, capa j
        k = self.wall.k(T)                                      # k(T) del NIST en cada celda
        Q = np.zeros((N, Nr))                                   # calor neto que entra a cada celda [W]

        # conducción en z (término d/dz(k dT/dz)): Fourier entre anillos vecinos, en cada capa
        k_z = 0.5 * (k[1:] + k[:-1])                            # k en la frontera (promedio de los dos anillos)
        F_z = k_z * self.A_z * (T[1:] - T[:-1]) / self.dz      # >0: el calor baja del anillo i+1 al i
        Q[:-1] += F_z
        Q[1:] -= F_z                                            # arriba y abajo no hay vecino: extremos aislados

        # conducción en r (término (1/r) d/dr(r k dT/dr)): entre capas vecinas, en cada anillo
        if Nr > 1:
            k_r = 0.5 * (k[:, 1:] + k[:, :-1])
            F_r = k_r * self.G_r * (T[:, 1:] - T[:, :-1])      # >0: el calor va de la capa j+1 a la j
            Q[:, :-1] += F_r
            Q[:, 1:] -= F_r

        # cara interna (r = R): sale el calor de ebullición + spray, con la T de la capa interna
        q_in, _, _ = self.q_inner(T[:, 0])
        Q[:, 0] -= q_in * self.A

        # cara externa (r = R + delta): entra calor del aire por convección natural, h_o (T_aire - T)
        q_out = self.U_V * (self.T_air - T[:, -1])
        Q[:, -1] += q_out * self.A_out

        # balance de cada celda: m c(T) dT/dt = Q  ->  dT/dt = Q / (m c(T))
        dTdt = Q / (self.m_cell * self.wall.c(T))
        # además acumulo el calor total por cada cara, para verificar el balance de energía
        return np.concatenate([dTdt.ravel(), [np.sum(q_in * self.A), np.sum(q_out * self.A_out)]])

    def _jac_sparsity(self):
        """Le dice al solver qué temperatura depende de cuál (cada celda solo depende de sus
        vecinas). No cambia el resultado, solo hace que BDF sea mucho más rápido."""
        N, Nr = self.N, self.Nr
        n = N * Nr
        S = lil_matrix((n + 2, n + 2), dtype=int)
        idx = lambda i, j: i * Nr + j
        for i in range(N):
            for j in range(Nr):
                p = idx(i, j)
                S[p, p] = 1
                for ii, jj in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):   # vecinas arriba, abajo, adentro, afuera
                    if 0 <= ii < N and 0 <= jj < Nr:
                        S[p, idx(ii, jj)] = 1
        inner = [idx(i, 0) for i in range(N)]
        outer = [idx(i, Nr - 1) for i in range(N)]
        for p in inner:            # el líquido que llega a un anillo depende de los anillos de arriba
            for q in inner:
                S[p, q] = 1
            S[n, p] = 1
        for p in outer:
            S[n + 1, p] = 1
        return S.tocsr()

    def cooldown(self, t_f, T0=None, n_out=None, rtol=1e-6, atol=1e-6):
        """Simula el preenfriamiento hasta t_f [s] con BDF (método implícito).
        Uso BDF porque las capas son muy delgadas (1 mm) y eso hace el sistema rígido:
        con RK45 (el del CR2) el paso de tiempo tendría que ser muy chico para ser estable."""
        T0 = self.T_air if T0 is None else T0                   # condición inicial: toda la pared a 298,15 K
        n_out = int(t_f) + 1 if n_out is None else n_out
        y0 = np.concatenate([np.full(self.N * self.Nr, T0), [0.0, 0.0]])
        t_eval = np.linspace(0, t_f, n_out)
        with warnings.catch_warnings():
            # las dos últimas variables (calor acumulado por cada cara) no afectan a ninguna
            # derivada; scipy avisa de un desborde al estimar esas columnas del Jacobiano, sin
            # efecto en la solución (se comprueba con energy_error)
            warnings.simplefilter("ignore", RuntimeWarning)
            sol = solve_ivp(self.sys_wall, (0, t_f), y0, method="BDF", t_eval=t_eval,
                            jac_sparsity=self._jac_sparsity(), rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        T3 = sol.y[:self.N * self.Nr].T.reshape(-1, self.N, self.Nr)   # T[tiempo, anillo, capa]
        w = self.m_cell / self.m_cell.sum()                     # peso de cada capa según su masa
        self.result = {"t": sol.t, "T": T3,
                       "T_w": T3 @ w,                           # T media en el espesor (comparable al CR2)
                       "T_in": T3[:, :, 0], "T_out": T3[:, :, -1],   # T de la cara interna y de la externa
                       "E_in": sol.y[-2], "E_out": sol.y[-1], "nfev": sol.nfev}
        return self.result

    # entalpía total de la pared [J], sumando todas las celdas; T con forma (N, Nr)
    def wall_energy(self, T):
        return np.sum(self.m_cell * self.wall.h(T))

    def energy_error(self):
        """Verificación (criterio 8): cambio de energía de la pared vs. calor neto que entró
        por las caras. Si el método está bien, la diferencia relativa debe ser < 1 %."""
        r = self.result
        dE = self.wall_energy(r["T"][-1]) - self.wall_energy(r["T"][0])
        dE_faces = r["E_out"][-1] - r["E_in"][-1]
        scale = max(abs(r["E_in"][-1]), abs(r["E_out"][-1]), abs(dE), 1e-12)
        return abs(dE - dE_faces) / scale

    def time_to(self, T_target=90.0):
        """Tiempo en que toda la pared (todas las celdas) baja de T_target [s]."""
        r = self.result
        idx = np.where(r["T"].max(axis=(1, 2)) <= T_target)[0]
        return r["t"][idx[0]] if len(idx) else np.nan