"""
Yo javiera Vigueras, declaro que utilice IA para la elaboración de los codigos, debido a que en base
 a las instrucciones se menciona que "Se puede usar IA para escribir, depurar y modificar el código, 
 y para documentarlo (comentarios, docstrings e instrucciones de ejecución en
README.md)."
Por lo que me hago responsable de mi decisión, tambien estan todos los codigos en la parte de IA y 
que comprendo el codigo, y que le he pedido a la IA que me lo explicara.
"""


"""
Funciones que arman el tanque del experimento de Zhu y otros (2018, ATE 141) para simular
el preenfriamiento con spray de LN2.
- create_zhu_spray: el tanque de la charla relámpago 2 (pared de 3 mm, temperatura uniforme en el espesor).
- create_spray_tank: el mismo tanque, pero con espesor y número de capas variables (entrega final).
"""
import numpy as np


# Tanque de la charla relámpago 2 (se mantiene igual, no se usa en los resultados finales)
def create_zhu_spray(m_spray=0.046, phi=0.0, mode="film", h_o=None, T_air=298.15,
                     T_MHF=150.0, K1=0.145, n_rings=120):
    """Tanque de Zhu y otros (2018), ATE 141: 100 L en total, de aluminio 5083, sin aislación.
    Se modela solo la sección cilíndrica (D = 0,4 m, H = 0,6 m, pared de 3 mm, 75 L),
    preenfriada con spray de LN2 a 1 atm con venteo abierto.
    h_o = None -> se calcula con convección natural (VDI F2) a la temperatura media
    de la pared durante el enfriamiento, (T_air + T_sat)/2."""
    from .tank_cooldown import TankCooldown
    from ..cryogens import Cryogen
    from ..heat_transfer.conveccion import h_natural_convection
    d_i, delta, H = 0.400, 0.003, 0.600                         # geometría del tanque [m]
    d_o = d_i + 2 * delta                                       # diámetro externo = interno + 2 espesores
    tank = TankCooldown(d_i, d_o, np.pi * d_i**2 / 4 * H)       # volumen interno del cilindro
    tank.cryogen = Cryogen(name="nitrogen")                     # el fluido es nitrógeno
    tank.cryogen.set_coolprops(101325)                          # propiedades de saturación a 1 atm (CoolProp)
    if h_o is None:
        T_media = 0.5 * (T_air + tank.cryogen.T_sat)            # temperatura media de la pared
        h_o = h_natural_convection(T_media, T_air, H, d_o)      # VDI F2, Ecs. (1)-(3)
    tank.set_HeatTransProps(U_L=h_o, U_V=h_o, T_air=T_air)      # uso U_V de CryoEvap para guardar h_o (cara externa)
    tank.set_wall(n_rings=n_rings)                              # pared dividida en 120 anillos en altura
    tank.set_boiling(T_MHF=T_MHF, K1=K1)                        # curva de ebullición (Leidenfrost 150 K, K1 del CHF)
    tank.set_spray(m_spray=m_spray, phi=phi, mode=mode)         # spray de 0,046 kg/s en modo película
    return tank


#  se definen los parámetros del tanque, considerando que el unio distinto con respecto al de Zhu seria el espesor que lo cambie a 0.010
def create_spray_tank(delta=0.010, material=None, n_layers=10, m_spray=0.046, phi=0.0,
                      mode="film", h_o=None, T_air=298.15, T_MHF=150.0, K1=0.145, n_rings=120):
    """Tanque de Zhu (D_i = 0,4 m, H = 0,6 m, spray de LN2 a 1 atm) con pared de espesor delta [m].
    n_layers = 1  -> temperatura uniforme en el espesor (modelo de la charla relámpago 2).
    n_layers > 1  -> pared resuelta en el espesor (r, z): etapa 1 del caso nuevo.
    material: Aluminium5083() (por defecto)."""
    from .tank_cooldown_2d import TankCooldown2D
    from ..cryogens import Cryogen
    from ..heat_transfer.conveccion import h_natural_convection
    d_i, H = 0.400, 0.600                                       # diámetro interno y altura de Zhu [m]
    d_o = d_i + 2 * delta                                       # con delta = 10 mm, d_o = 0,42 m
    tank = TankCooldown2D(d_i, d_o, np.pi * d_i**2 / 4 * H)     # ahora uso la clase con capas en r
    tank.cryogen = Cryogen(name="nitrogen")
    tank.cryogen.set_coolprops(101325)                          # T_sat = 77,36 K y h_fg a 1 atm
    if h_o is None:
        T_media = 0.5 * (T_air + tank.cryogen.T_sat)            # temperatura media de la pared
        h_o = h_natural_convection(T_media, T_air, H, d_o)    
    tank.set_HeatTransProps(U_L=h_o, U_V=h_o, T_air=T_air)      # U_V guarda h_o (cara externa)
    tank.set_wall(material=material, n_rings=n_rings, n_layers=n_layers)   # malla: 120 anillos x 10 capas
    tank.set_boiling(T_MHF=T_MHF, K1=K1)                        # curva de ebullición 
    tank.set_spray(m_spray=m_spray, phi=phi, mode=mode)         
    return tank