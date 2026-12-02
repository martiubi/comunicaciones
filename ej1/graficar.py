import numpy as np
import matplotlib.pyplot as plt

N_SIMBOLOS_MOSTRAR = 12

NOMBRES = {"UNRZ": "Unipolar NRZ", "URZ": "Unipolar RZ", "PNRZ": "Polar NRZ", "PRZ": "Polar RZ",
           "MANCHESTER": "Manchester", "AMI": "AMI (bipolar)", "MARIO": "M-ario"}

def graficar_senales_PSD(simbolos, senal, t, psd, psd_estimada, formato, k, pulso, alfa, sps):
    print("Graficando señales y PSD...")
    nombre = NOMBRES[formato] + (f" (M = {2**k})" if formato == "MARIO" else "")
    if pulso == "nyquist":
        nombre += f" - pulso de Nyquist, roll-off {int(round(alfa * 100))} %"
    else:
        nombre += " - pulso rectangular"
    n = N_SIMBOLOS_MOSTRAR * sps

    fig, ax = plt.subplots(3, 1, figsize=(10, 9))
    fig.suptitle(nombre, fontweight="bold")

    # Símbolos transmitidos
    ax[0].step(t[:n], np.repeat(simbolos, sps)[:n], where="post")
    ax[0].set_title(f"Símbolos transmitidos (primeros {N_SIMBOLOS_MOSTRAR})")
    ax[0].set_ylabel("Símbolo")
    ax[0].grid(True)

    # Señal en banda base
    ax[1].plot(t[:n], senal[:n], linewidth=1.2)
    if pulso == "nyquist":                                   # instantes de muestreo (ISI nula)
        idx = np.arange(sps // 2, n, sps)
        ax[1].plot(t[idx], senal[idx], "ro", markersize=4, label="instantes de muestreo")
        ax[1].legend(loc="upper right")
    ax[1].set_title("Señal en banda base")
    ax[1].set_ylabel("Amplitud [A]")
    ax[1].set_xlabel("Tiempo [s]  (rb = 1 bit/s)")
    ax[1].grid(True)

    # PSD teórica vs. estimada
    f, p, lineas = psd
    ax[2].plot(f, p, label="Teórica", linewidth=1.5)
    if psd_estimada is not None:
        fe, pe = psd_estimada
        ax[2].plot(fe, pe, color="gray", alpha=0.5, linewidth=0.8, label="Estimada (Welch)")

    # Límite vertical: las deltas no estan a escala, se dibujan a 85% de la altura máxima de la PSD
    ymax = 1.2 * np.max(p)
    altura = 0.85 * ymax
    for i, (f0, _) in enumerate(lineas):
        ax[2].vlines(f0, 0, altura, colors="r", linewidth=1.2)
        ax[2].plot(f0, altura, "r^", markersize=5,
                   label="δ (posición, sin escala)" if i == 0 else None)
        
    ax[2].set_xlim(f[0], f[-1])
    ax[2].set_ylim(0, ymax)
    ax[2].set_title("Densidad espectral de potencia")
    ax[2].set_xlabel("Frecuencia [Hz]  (f / rb)")
    ax[2].set_ylabel("PSD [A²/Hz]")
    ax[2].grid(True)
    ax[2].legend(loc="upper right")

    fig.tight_layout()
    plt.show(block=False)

def graficar_tasa_error(tasa_error, formato, k):
    print("Graficando tasa de error...")
    ebn0_db, pb_teorico, pb_sim = tasa_error
    nombre = NOMBRES[formato] + (f" (M = {2**k})" if formato == "MARIO" else "")
    fig = plt.figure(figsize=(7, 5))
    plt.semilogy(ebn0_db, pb_teorico, "-", label="Teórica")
    con_errores = pb_sim > 0                                 # sin puntos sin errores observados
    plt.semilogy(ebn0_db[con_errores], pb_sim[con_errores], "o", markersize=4, label="Simulación")
    plt.legend()
    plt.title(f"Tasa de error de bit - {nombre}")
    plt.xlabel("γb = Eb/N0 [dB]")
    plt.ylabel("Pb")
    plt.ylim(1e-8, 1)
    plt.grid(True, which="both", alpha=0.4)
    fig.tight_layout()
    plt.show(block=False)