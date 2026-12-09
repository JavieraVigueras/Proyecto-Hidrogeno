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




"""
Cara externa del tanque: convección natural del aire sobre un cilindro vertical.
Ecuaciones del VDI Heat Atlas: cap. F1 p. 664 (Ra, Pr, Nu) y cap. F2 p. 667, Ecs. (1)-(3).
"""
import CoolProp.CoolProp as CP   # CoolProp entrega las propiedades del aire (k, mu, rho, cp)

G = 9.81  # m/s2


def h_natural_convection(T_s, T_air, H, D, P=101325.0):
    """Coeficiente de convección natural h_o [W/m2K] del aire sobre un cilindro vertical.
    T_s: temperatura de la superficie [K]; T_air: temperatura del aire [K];
    H: altura [m] (longitud característica); D: diámetro externo [m]."""
    # las propiedades del aire se evalúan a la temperatura media entre la pared y el aire
    T_f = 0.5 * (T_s + T_air)
    # propiedades del aire a T_f y 1 atm, sacadas de CoolProp
    k = CP.PropsSI("L", "T", T_f, "P", P, "Air")     # conductividad térmica [W/m K]
    mu = CP.PropsSI("V", "T", T_f, "P", P, "Air")    # viscosidad dinámica [Pa s]
    rho = CP.PropsSI("D", "T", T_f, "P", P, "Air")   # densidad [kg/m3]
    cp = CP.PropsSI("C", "T", T_f, "P", P, "Air")    # calor específico [J/kg K]
    nu = mu / rho                                    # viscosidad cinemática [m2/s]
    alpha = k / (rho * cp)                           # difusividad térmica del aire [m2/s]
    Pr = nu / alpha                                  # número de Prandtl 
    beta = 1.0 / T_air                               
    # número de Rayleigh con la altura H como largo característico (VDI F1, Ec. 7)
    Ra = G * beta * abs(T_air - T_s) * H**3 / (nu * alpha)
    f1 = (1.0 + (0.492 / Pr) ** (9.0 / 16.0)) ** (-16.0 / 9.0)        # función de Pr, VDI F2 Ec. (2)
    Nu_plate = (0.825 + 0.387 * (Ra * f1) ** (1.0 / 6.0)) ** 2         # Nusselt de placa vertical, VDI F2 Ec. (1)
    Nu = Nu_plate + 0.97 * H / D                                       # corrección para cilindro vertical, VDI F2 Ec. (3)
    return Nu * k / H