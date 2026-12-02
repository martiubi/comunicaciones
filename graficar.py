import matplotlib.pyplot as plt

def graficar_senales_PSD(senal_base, senal_modulada, t, PSD, tasa_error, tipo_modulacion, k, fc):
    print("Graficando señales y PSD...")
    # Crea 1 ventana con 2 filas y 1 columna, compartiendo el eje X (tiempo)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    fig.suptitle(f"Simulación {tipo_modulacion} (M = {2**k}, fc = {fc} Hz)")

    # 1. Gráfico superior: Señal banda base
    ax1.plot(t, senal_base, color="tab:blue", linewidth=1.5)
    ax1.set_ylabel("Símbolo")
    ax1.set_title("Señal Banda Base")
    ax1.grid(True, linestyle="--", alpha=0.6)

    # 2. Gráfico inferior: Señal modulada
    ax2.plot(t, senal_modulada, color="tab:orange", linewidth=1.2)
    ax2.set_xlabel("Tiempo (s)")
    ax2.set_ylabel("Amplitud")
    ax2.set_title("Señal Modulada")
    ax2.grid(True, linestyle="--", alpha=0.6)

    # Muestra los primeros 10 segundos para ver con claridad las ondas y transiciones
    ax2.set_xlim(0, 10)

    plt.tight_layout()
    plt.show()

def graficar_tasa_error(tasa_error, tipo_modulacion, k, fc):
    print("Graficando tasa de error...")