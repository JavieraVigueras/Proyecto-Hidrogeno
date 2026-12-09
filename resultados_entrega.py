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
Genera todas las figuras y tablas de la entrega final.

Pregunta: ¿cuánto N2 se pierde, y a qué velocidad, al llenar el tanque CON y SIN
preenfriamiento con spray?

  Caso base  (sin preenfriamiento): CryoEvap con la pared a temperatura ambiente
             (T_init = True): la pared tibia le entrega su calor al líquido al inicio.
  Caso nuevo (con preenfriamiento): etapa 1 = el spray enfría la pared (modelo r-z,
             tank_cooldown_2d.py); etapa 2 = CryoEvap con la pared ya fría.

Salidas (carpeta resultados_entrega/):
  fig1_mapas_z_r.png        mapas de temperatura z vs. r de la etapa 1 (formato de Min)
  fig2_N2_perdido.png       N2 perdido acumulado vs. tiempo (base y nuevo)
  fig3_tasa_perdida.png     tasa de pérdida de N2 vs. tiempo desde el llenado
  tabla1_base_vs_nuevo.md   comparación con diferencias relativas (%)
  tabla2_verificacion.md    balance de energía de la etapa 1 (< 1 %)
  resultados.npz            números de todas las corridas

Uso:
  python resultados_entrega.py   (~1,5 min)
"""
import os
import time
import numpy as np
import matplotlib.pyplot as plt
from cryoevap.storage_tanks.spray import create_spray_tank
from cryoevap.storage_tanks.almacenamiento import create_storage_tank, simulate_storage

# ------------------------------------------------------------ datos del caso (decisiones)
CARPETA = "resultados_entrega"
DELTA = 0.010            # m, espesor de la pared (decisión 21)
N_CAPAS = 10             # capas en el espesor (decisión 23)
M_SPRAY = 0.046          # kg/s, ensayo C1 de Zhu (ATE 141, Tabla 1, p. 1013)
T_FRIA = 90.0            # K: "pared fría" = todas las celdas bajo 90 K (como en el CR2)
T_ETAPA1 = 1000.0        # s simulados de spray (alcanza para enfriar 10 mm)
T_ALMAC = 3600.0         # s de almacenamiento después del llenado (1 hora)
TAUS = [0, 0.25, 0.5, 0.75, 0.9, 0.95, 1.0]   # decisiones 25 y 26

os.makedirs(CARPETA, exist_ok=True)
inicio = time.time()


def minutos():
    return f"[{(time.time() - inicio) / 60:5.1f} min]"


# ============================================================ ETAPA 1: preenfriamiento con spray
print(f"{minutos()} Etapa 1: preenfriamiento con spray ({N_CAPAS} capas, {DELTA*1e3:.0f} mm)...", flush=True)
spray = create_spray_tank(delta=DELTA, n_layers=N_CAPAS, m_spray=M_SPRAY)
r1 = spray.cooldown(T_ETAPA1, n_out=int(T_ETAPA1) + 1)
t_frio = spray.time_to(T_FRIA)
i_frio = int(np.argmin(abs(r1["t"] - t_frio)))
w = spray.m_cell / spray.m_cell.sum()
T_pared_fria = float(np.mean(r1["T"][i_frio] @ w))       # T media de la pared al llenar [K]
h_fg = spray.h_fg
m_spray_total = M_SPRAY * t_frio                          # N2 entregado por el spray [kg]
m_evap_pared = r1["E_in"][i_frio] / h_fg                  # N2 que evapora el calor de la pared [kg]
dT_esp = float((r1["T_out"] - r1["T_in"]).max())          # máx. diferencia cara externa - interna [K]
err_e1 = spray.energy_error()
print(f"{minutos()}   t_frío = {t_frio:.0f} s | T media al llenar = {T_pared_fria:.1f} K | "
      f"N2 spray = {m_spray_total:.1f} kg | ΔT espesor máx. = {dT_esp:.1f} K", flush=True)

# ------------------------------------------------------------ Fig. 1: mapas z vs. r (formato de Min)
r_mm = (spray.r_c - spray.R) * 1e3                        # posición en el espesor [mm] (0 = cara interna)
fig, axs = plt.subplots(1, len(TAUS), figsize=(3.1 * len(TAUS), 4.2))
for ax, tau in zip(axs, TAUS):
    i = int(np.argmin(abs(r1["t"] - tau * t_frio)))
    T = r1["T"][i]
    niveles = np.linspace(T.min(), T.max() + 1e-6, 13)    # escala propia en cada panel (decisión 26)
    cf = ax.contourf(r_mm, spray.z, T, levels=niveles, cmap="turbo")
    ax.set_box_aspect(1)
    ax.set_title(f"τ = {tau:g}  (t = {r1['t'][i]:.0f} s)", fontsize=9)
    ax.set_xlabel("r − R [mm]", fontsize=8)
    rango = T.max() - T.min()
    formato = "%.0f" if rango > 20 else ("%.1f" if rango > 2 else "%.2f")
    cb = fig.colorbar(cf, ax=ax, orientation="horizontal", pad=0.22, format=formato)
    cb.set_ticks(np.linspace(T.min(), T.max(), 4))
    cb.ax.tick_params(labelsize=7, rotation=45)
axs[0].set_ylabel("altura z [m]")
fig.suptitle("Temperatura de la pared [K] en altura (z) y en el espesor (r) durante el preenfriamiento "
             f"(aluminio 5083, {DELTA*1e3:.0f} mm). τ = t / t_frío, t_frío = {t_frio:.0f} s.\n"
             "Izquierda de cada panel: cara interna (N2); derecha: cara externa (aire). "
             "OJO: cada panel tiene su propia escala de colores.", fontsize=9, y=1.06)
fig.savefig(f"{CARPETA}/fig1_mapas_z_r.png", dpi=200, bbox_inches="tight")
plt.close(fig)

# ============================================================ ETAPA 2: almacenamiento (CryoEvap)
# Caso base: se llena con la pared tibia y se simula el mismo tiempo total que el caso nuevo
print(f"{minutos()} Etapa 2, caso base: CryoEvap con la pared a temperatura ambiente...", flush=True)
tk_base = create_storage_tank(delta=DELTA)                       # T_init = True
t_base_f = float(np.ceil(T_ALMAC + t_frio))
base = simulate_storage(tk_base, t_f=t_base_f)
print(f"{minutos()}   N2 perdido en {t_base_f:.0f} s = {base['m_lost'][-1]:.2f} kg", flush=True)

print(f"{minutos()} Etapa 2, caso nuevo: CryoEvap con la pared a {T_pared_fria:.1f} K...", flush=True)
tk_new = create_storage_tank(delta=DELTA, T_wall0=T_pared_fria)
nuevo = simulate_storage(tk_new, t_f=T_ALMAC)
print(f"{minutos()}   N2 perdido (solo almacenamiento) = {nuevo['m_lost'][-1]:.2f} kg", flush=True)

# ------------------------------------------------------------ armar las curvas de N2 perdido
# Eje de tiempo común: tiempo desde que empieza la operación.
#   base : el tanque se llena en t = 0.
#   nuevo: spray de 0 a t_frío (se gasta M_SPRAY kg/s) y se llena en t = t_frío.
t_op_new = np.concatenate([r1["t"][: i_frio + 1], t_frio + nuevo["t"][1:]])
m_op_new = np.concatenate([M_SPRAY * r1["t"][: i_frio + 1], m_spray_total + nuevo["m_lost"][1:]])

# valores comparables al mismo tiempo total de operación
t_total = t_frio + T_ALMAC
m_base_total = float(np.interp(t_total, base["t"], base["m_lost"]))
m_new_total = float(m_op_new[-1])
# variante: contando en la etapa 1 solo el N2 que evapora el calor de la pared (no todo el spray)
m_new_total_evap = m_evap_pared + float(nuevo["m_lost"][-1])
# y en la primera hora después del llenado
m_base_1h = float(np.interp(T_ALMAC, base["t"], base["m_lost"]))
m_new_1h = float(nuevo["m_lost"][-1])
pico_base, pico_new = float(base["rate"].max()), float(nuevo["rate"].max())
tasa_final_base = float(np.interp(T_ALMAC, base["t"], base["rate"]))
tasa_final_new = float(nuevo["rate"][-1])


def dif(nuevo_, base_):
    return 100.0 * (nuevo_ - base_) / base_


# ------------------------------------------------------------ Fig. 2: N2 perdido acumulado
fig, ax = plt.subplots(figsize=(7.5, 4.8))
ax.plot(base["t"] / 60, base["m_lost"], lw=2.2, label="Sin preenfriamiento (CryoEvap, pared tibia)")
ax.plot(t_op_new / 60, m_op_new, lw=2.2, label="Con preenfriamiento (spray + CryoEvap)")
ax.axvline(t_frio / 60, color="gray", ls=":", lw=1.5)
ax.text(t_frio / 60, ax.get_ylim()[1] * 0.05, "  llenado\n  (caso nuevo)", color="gray", fontsize=8)
ax.set_xlabel("Tiempo desde el inicio de la operación [min]")
ax.set_ylabel("N$_2$ perdido acumulado [kg]")
ax.set_title("N$_2$ perdido: spray (caso nuevo) + evaporación durante el almacenamiento")
ax.grid(alpha=0.3)
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(f"{CARPETA}/fig2_N2_perdido.png", dpi=200)
plt.close(fig)

# ------------------------------------------------------------ Fig. 3: tasa de pérdida
fig, ax = plt.subplots(figsize=(7.5, 4.8))
ax.plot(base["t"] / 60, base["rate"], lw=2.2, label="Sin preenfriamiento (pared tibia)")
ax.plot(nuevo["t"] / 60, nuevo["rate"], lw=2.2, label="Con preenfriamiento (pared fría)")
ax.set_xlim(0, T_ALMAC / 60)
ax.set_xlabel("Tiempo desde el llenado [min]")
ax.set_ylabel("Tasa de evaporación del N$_2$ [kg/h]")
ax.set_title("Velocidad de pérdida de N$_2$ durante el almacenamiento")
ax.grid(alpha=0.3)
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(f"{CARPETA}/fig3_tasa_perdida.png", dpi=200)
plt.close(fig)

# ------------------------------------------------------------ Tabla 1
with open(f"{CARPETA}/tabla1_base_vs_nuevo.md", "w", encoding="utf-8") as f:
    f.write(f"Tanque de Zhu (D = 0,4 m, H = 0,6 m), pared de aluminio 5083 de {DELTA*1e3:.0f} mm, "
            f"N2 a 1 atm, llenado inicial LF = 0,97.\n\n")
    f.write("| Magnitud | Sin preenfriamiento (base) | Con preenfriamiento (nuevo) | Diferencia relativa |\n")
    f.write("|---|---|---|---|\n")
    f.write(f"| N2 perdido al mismo tiempo de operación ({t_total/60:.0f} min) [kg] | {m_base_total:.2f} "
            f"| {m_new_total:.2f} | {dif(m_new_total, m_base_total):+.1f} % |\n")
    f.write(f"| Ídem, contando en la etapa 1 solo el N2 evaporado por la pared [kg] | {m_base_total:.2f} "
            f"| {m_new_total_evap:.2f} | {dif(m_new_total_evap, m_base_total):+.1f} % |\n")
    f.write(f"| N2 perdido en la 1.ª hora después del llenado [kg] | {m_base_1h:.2f} | {m_new_1h:.2f} "
            f"| {dif(m_new_1h, m_base_1h):+.1f} % |\n")
    f.write(f"| Tasa máxima de evaporación después del llenado [kg/h] | {pico_base:.2f} | {pico_new:.2f} "
            f"| {dif(pico_new, pico_base):+.1f} % |\n")
    f.write(f"| Tasa de evaporación 1 h después del llenado [kg/h] | {tasa_final_base:.2f} "
            f"| {tasa_final_new:.2f} | {dif(tasa_final_new, tasa_final_base):+.1f} % |\n")
    f.write("\nDetalle del caso nuevo (etapa 1, preenfriamiento con spray):\n\n")
    f.write(f"- Tiempo hasta que toda la pared baja de {T_FRIA:.0f} K: {t_frio:.0f} s\n")
    f.write(f"- N2 entregado por el spray (M_SPRAY x t_frío): {m_spray_total:.2f} kg\n")
    f.write(f"- N2 que alcanza a evaporar el calor de la pared (E_in / h_fg): {m_evap_pared:.2f} kg\n")
    f.write(f"- Temperatura media de la pared al llenar: {T_pared_fria:.1f} K\n")
    f.write(f"- Diferencia máxima de temperatura entre cara externa e interna: {dT_esp:.1f} K\n")
    f.write("\nDatos de CryoEvap (supuestos S1-S7 de almacenamiento.py): "
            f"k_w = {tk_base.info['k_w']:.1f} W/m K, c_w = {tk_base.info['cp_w']:.0f} J/kg K, "
            f"h_L = {tk_base.info['h_L']:.1f} W/m2 K, h_o = {tk_base.info['h_o']:.2f} W/m2 K, "
            f"masa inicial de líquido = {tk_base.info['m_L0']:.1f} kg.\n")

# ------------------------------------------------------------ Tabla 2: verificación
with open(f"{CARPETA}/tabla2_verificacion.md", "w", encoding="utf-8") as f:
    f.write("Error relativo del balance de energía (criterio: < 1 %)\n\n")
    f.write("| Simulación | Qué se compara | Error relativo |\n|---|---|---|\n")
    f.write(f"| Etapa 1 (spray, {N_CAPAS} capas) | cambio de energía de la pared vs. calor por las caras "
            f"| {100*err_e1:.1e} % |\n")
    f.write("\nLa etapa 2 usa las ecuaciones originales de CryoEvap (código del profesor, sin cambios); "
            "su verificación es la de sus autores (Huerta y Vesovic).\n")

np.savez(f"{CARPETA}/resultados.npz", t_etapa1=r1["t"], T_in=r1["T_in"], T_out=r1["T_out"],
         T_w=r1["T_w"], t_base=base["t"], m_base=base["m_lost"], rate_base=base["rate"],
         t_nuevo=nuevo["t"], m_nuevo=nuevo["m_lost"], rate_nuevo=nuevo["rate"],
         t_op_nuevo=t_op_new, m_op_nuevo=m_op_new, t_frio=t_frio, m_spray=m_spray_total)

print(f"{minutos()} Listo. Resultados en la carpeta {CARPETA}/")