import numpy as np
import matplotlib.pyplot as plt

def mostrar():
    plt.show()

def graficar_senales_PSD(senal_base, senal_modulada, t, psd, tasa_error, tipo_modulacion, k, fc):
    print("Graficando señales y PSD...")
    f, psd_cont, f_deltas, peso_deltas = psd

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 8))
    fig.suptitle(f"Simulación {tipo_modulacion} (M = {2**k}, fc = {fc} Hz)")

    # Corte por índice (vista sin copia en RAM) hasta t = 10 s
    fin = np.searchsorted(t, 10.0, side="right")
    t_vis = t[:fin]

    # 1. Señal banda base (comparte eje X con ax2)
    ax1.sharex(ax2)
    ax1.plot(t_vis, senal_base[:fin], color="tab:blue", linewidth=1.5)
    ax1.set_ylabel("Símbolo")
    ax1.set_title("Señal Banda Base")
    ax1.tick_params(labelbottom=False)
    ax1.grid(True, linestyle="--", alpha=0.6)

    # 2. Señal modulada
    ax2.plot(t_vis, senal_modulada[:fin], color="tab:orange", linewidth=1.2)
    ax2.set_xlabel("Tiempo (s)")
    ax2.set_ylabel("Amplitud")
    ax2.set_title("Señal Modulada")
    ax2.set_xlim(0, 10)
    ax2.grid(True, linestyle="--", alpha=0.6)

    # 3. Densidad Espectral de Potencia (PSD)
    ax3.plot(f, psd_cont, color="tab:green", linewidth=1.5, label="Componente continua")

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

    if max_y > 0:
        ax3.set_ylim(0, max_y * 1.15)
    ax3.set_xlim(f[0], f[-1])
    ax3.set_xlabel("Frecuencia (Hz)")
    ax3.set_ylabel("PSD (W/Hz)")
    ax3.set_title("Densidad Espectral de Potencia (PSD)")
    ax3.grid(True, linestyle="--", alpha=0.6)

    plt.tight_layout()

def graficar_tasa_error(tasa_error, tipo_modulacion, k, fc):
    if tasa_error is None:
        return

    print("Graficando tasa de error...")
    eb_n0_db_teo, pb_teo, eb_n0_db_sim, ber_sim = tasa_error

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.set_title(f"Tasa de Error de Bit (BER) - {tipo_modulacion} (M = {2**k}, fc = {fc} Hz)")

    # Curva teórica continua y puntos de simulación Monte Carlo
    ax.semilogy(eb_n0_db_teo, pb_teo, color="tab:blue", linewidth=1.8, label="Teórica ($P_b$)")
    ax.semilogy(eb_n0_db_sim, ber_sim, "o", color="tab:red", markersize=6, label="Simulada (Monte Carlo)")

    # Limita el eje vertical para que la caída teórica extrema no aplaste los puntos simulados
    ax.set_ylim(1e-7, 1)
    ax.set_xlim(eb_n0_db_teo[0], eb_n0_db_teo[-1])

    ax.set_xlabel(r"$\gamma_b = E_b / N_0$ (dB)")
    ax.set_ylabel("Probabilidad de Error de Bit (BER)")
    ax.grid(True, which="both", linestyle="--", alpha=0.6)
    ax.legend(loc="upper right")

    plt.tight_layout()