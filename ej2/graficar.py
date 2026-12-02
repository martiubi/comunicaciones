import numpy as np
import matplotlib.pyplot as plt


# ==============================================================================
# SECCIÓN 1: GRÁFICO DE SEÑALES EN EL TIEMPO Y DENSIDAD ESPECTRAL (PSD)
# ==============================================================================

def graficar_senales_PSD(senal_base, senal_modulada, t, psd, tasa_error=None, tipo_modulacion="", k=1, fc=1):
    """
    Construye una ventana con 3 subgráficos apilados verticalmente:
      1. Señal banda base original (primeros 10 segundos).
      2. Señal pasabanda modulada (primeros 10 segundos).
      3. Densidad Espectral de Potencia (PSD) bilateral en frecuencia.

    Nota: El parámetro 'tasa_error' se mantiene por compatibilidad de firma con
    simulacion.py, ya que la curva de BER se grafica en una ventana separada.
    """
    print("Graficando señales y PSD...")

    # Desempaqueta los 4 componentes devueltos por el módulo PSD
    f, psd_cont, f_deltas, peso_deltas = psd

    # Se crea la figura con 3 filas y 1 columna.
    # No se usa sharex=True global porque ax1 y ax2 están en tiempo (s) mientras
    # que ax3 está en frecuencia (Hz).
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 8))
    fig.suptitle(f"Simulación {tipo_modulacion} (M = {2**k}, fc = {fc} Hz)")

    # Corte por índice mediante búsqueda binaria (searchsorted):
    # Crea una "vista" de los primeros 10 segundos sin duplicar arreglos en RAM.
    fin = np.searchsorted(t, 10.0, side="right")
    t_vis = t[:fin]

    # --------------------------------------------------------------------------
    # Subgráfico 1: Señal Banda Base (símbolos de información sin codificar)
    # --------------------------------------------------------------------------
    ax1.sharex(ax2)  # Sincroniza zoom y desplazamiento horizontal con ax2
    ax1.plot(t_vis, senal_base[:fin], color="tab:blue", linewidth=1.5)
    ax1.set_ylabel("Símbolo")
    ax1.set_title("Señal Banda Base")
    ax1.tick_params(labelbottom=False)  # Oculta números del eje X para no superponer con ax2
    ax1.grid(True, linestyle="--", alpha=0.6)

    # --------------------------------------------------------------------------
    # Subgráfico 2: Señal Modulada en pasabanda
    # --------------------------------------------------------------------------
    ax2.plot(t_vis, senal_modulada[:fin], color="tab:orange", linewidth=1.2)
    ax2.set_xlabel("Tiempo (s)")
    ax2.set_ylabel("Amplitud")
    ax2.set_title("Señal Modulada")
    ax2.set_xlim(0, 10)
    ax2.grid(True, linestyle="--", alpha=0.6)

    # --------------------------------------------------------------------------
    # Subgráfico 3: Densidad Espectral de Potencia (PSD)
    # --------------------------------------------------------------------------
    # Componente continua del espectro (lóbulos sinc^2)
    ax3.plot(f, psd_cont, color="tab:green", linewidth=1.5, label="Componente continua")

    # Componente discreta (impulsos de Dirac presentes en M-ASK y M-FSK):
    # Se representan con líneas verticales y flechas cuya altura indica su peso.
    max_y = np.max(psd_cont)
    if len(f_deltas) > 0 and peso_deltas > 0:
        ax3.vlines(
            f_deltas, 0, peso_deltas,
            color="tab:red", linewidth=1.8,
            label=f"Deltas (peso = {peso_deltas:.4g})"
        )
        ax3.plot(f_deltas, np.full(len(f_deltas), peso_deltas), "^", color="tab:red", markersize=7)
        ax3.legend(loc="upper right")
        max_y = max(max_y, peso_deltas)

    # Margen superior del 15% para que las flechas de las deltas no toquen el borde
    if max_y > 0:
        ax3.set_ylim(0, max_y * 1.15)

    ax3.set_xlim(f[0], f[-1])
    ax3.set_xlabel("Frecuencia (Hz)")
    ax3.set_ylabel("PSD (W/Hz)")
    ax3.set_title("Densidad Espectral de Potencia (PSD)")
    ax3.grid(True, linestyle="--", alpha=0.6)

    plt.tight_layout()


# ==============================================================================
# SECCIÓN 2: GRÁFICO DE DESEMPEÑO — TASA DE ERROR DE BIT (BER)
# ==============================================================================

def graficar_tasa_error(tasa_error, tipo_modulacion, k, fc):
    """
    Construye una segunda ventana independiente en escala semilogarítmica
    comparando la probabilidad de error de bit teórica (curva continua) contra
    los resultados de la simulación Monte Carlo (puntos discretos).
    """
    if tasa_error is None:
        return

    print("Graficando tasa de error...")
    eb_n0_db_teo, pb_teo, eb_n0_db_sim, ber_sim = tasa_error

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.set_title(f"Tasa de Error de Bit (BER) - {tipo_modulacion} (M = {2**k}, fc = {fc} Hz)")

    # Eje Y logarítmico (semilogy) para visualizar variaciones de varios órdenes
    # de magnitud en la probabilidad de error frente a gamma_b en dB.
    ax.semilogy(eb_n0_db_teo, pb_teo, color="tab:blue", linewidth=1.8, label="Teórica ($P_b$)")
    ax.semilogy(eb_n0_db_sim, ber_sim, "o", color="tab:red", markersize=6, label="Simulada (Monte Carlo)")

    # Piso vertical en 1e-7: con 120.000 bits simulados, la mínima BER medible
    # es ~8.3e-6; este límite evita que la caída teórica extrema aplaste los puntos.
    ax.set_ylim(1e-7, 1)
    ax.set_xlim(eb_n0_db_teo[0], eb_n0_db_teo[-1])

    ax.set_xlabel(r"$\gamma_b = E_b / N_0$ (dB)")
    ax.set_ylabel("Probabilidad de Error de Bit (BER)")
    ax.grid(True, which="both", linestyle="--", alpha=0.6)
    ax.legend(loc="upper right")

    plt.tight_layout()


# ==============================================================================
# SECCIÓN 3: DESPLIEGUE CENTRALIZADO DE VENTANAS
# ==============================================================================

def mostrar():
    """
    Despliega en pantalla todas las figuras construidas previamente en memoria.
    Se invoca una única vez al final de la simulación para permitir abrir en
    simultáneo la ventana de señales/PSD y la de BER sin bloquearse entre sí.
    """
    plt.show()