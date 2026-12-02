import numpy as np
from scipy.signal import welch

# ---------------------------------------------------------------
# Densidad espectral de potencia (apunte, sec. 1.6, ec. 1.39):
#   Gx(f) = sigma_a^2 r |P(f)|^2 + (m_a r)^2 sum_n |P(n r)|^2 delta(f - n r)
# con r = 1/D la tasa de símbolos. Para AMI (símbolos correlacionados) se usa
#   Gx(f) = r |P(f)|^2 * sum_k Ra(k) exp(-j 2 pi f k D)   (ec. 1.32-1.33)
# Todas las funciones devuelven (f, psd_continua, lineas) con lineas = [(f0, peso_delta), ...]
# ---------------------------------------------------------------

RB = 1.0          # Velocidad binaria [bits/s]; el tiempo se mide en tiempos de bit
A = 1.0

def _eje_f(D):
    fmax = 6.0 / D
    return np.linspace(-fmax, fmax, 6001), fmax

def _H_nyquist(f, D, alfa):
    """Espectro de coseno realzado normalizado (1 en la banda plana)."""
    x = np.abs(f) * D
    f1, f2 = (1 - alfa) / 2, (1 + alfa) / 2
    H = np.zeros_like(x)
    H[x <= f1] = 1.0
    if alfa > 0:
        m = (x > f1) & (x < f2)
        H[m] = 0.5 * (1 + np.cos(np.pi / alfa * (x[m] - f1)))
    return H

def _P2(f, D, pulso, alfa, duty=1.0):
    """|P(f)|^2 del pulso (transformada de un pulso de altura 1)."""
    if pulso == "nyquist":
        return D**2 * _H_nyquist(f, D, alfa)**2
    tau = duty * D
    return tau**2 * np.sinc(f * tau)**2

# ---------------------------- Unipolar ----------------------------
def obtener_psd_UNRZ(pulso="rectangular", alfa=0.0):
    print("Calculando PSD para Unipolar NRZ...")
    D = 1.0 / RB
    f, _ = _eje_f(D)
    sigma2, ma = A**2 / 4, A / 2                       # a_k = 0, A equiprobables
    psd = sigma2 * (1 / D) * _P2(f, D, pulso, alfa)
    lineas = [(0.0, ma**2)]                            # |P(n r)|^2 = 0 para n != 0
    return f, psd, lineas

def obtener_psd_URZ(pulso="rectangular", alfa=0.0):
    print("Calculando PSD para Unipolar RZ...")
    D = 1.0 / RB
    f, fmax = _eje_f(D)
    sigma2, ma = A**2 / 4, A / 2
    psd = sigma2 * (1 / D) * _P2(f, D, "rectangular", 0.0, duty=0.5)
    lineas = []
    for n in range(-int(fmax * D), int(fmax * D) + 1):
        peso = (ma / D)**2 * _P2(np.array([n / D]), D, "rectangular", 0.0, duty=0.5)[0]
        if peso > 1e-12:
            lineas.append((n / D, peso))               # A^2/16 sinc^2(n/2) (ejemplo del apunte)
    return f, psd, lineas

# ------------------------------ Polar ------------------------------
def obtener_psd_PNRZ(pulso="rectangular", alfa=0.0):
    print("Calculando PSD para Polar NRZ...")
    D = 1.0 / RB
    f, _ = _eje_f(D)
    psd = (A**2 / 4) * (1 / D) * _P2(f, D, pulso, alfa)    # m_a = 0, sigma^2 = A^2/4
    return f, psd, []

def obtener_psd_PRZ(pulso="rectangular", alfa=0.0):
    print("Calculando PSD para Polar RZ...")
    D = 1.0 / RB
    f, _ = _eje_f(D)
    psd = (A**2 / 4) * (1 / D) * _P2(f, D, "rectangular", 0.0, duty=0.5)
    return f, psd, []

# ----------------------------- Manchester -----------------------------
def obtener_psd_MANCHESTER(pulso="rectangular", alfa=0.0):
    print("Calculando PSD para Manchester...")
    D = 1.0 / RB
    f, _ = _eje_f(D)
    P2 = D**2 * np.sinc(f * D / 2)**2 * np.sin(np.pi * f * D / 2)**2
    return f, (A**2 / 4) * (1 / D) * P2, []

# -------------------------------- AMI --------------------------------
def obtener_psd_AMI(pulso="rectangular", alfa=0.0):
    print("Calculando PSD para AMI...")
    D = 1.0 / RB
    f, _ = _eje_f(D)
    # Ra(0) = A^2/8, Ra(±1) = -A^2/16, Ra(k) = 0 si |k| >= 2  ->  Sa(f) = (A^2/4) sin^2(pi f D)
    Sa = (A**2 / 4) * np.sin(np.pi * f * D)**2
    return f, (1 / D) * _P2(f, D, "rectangular", 0.0) * Sa, []

# ------------------------------- M-ario -------------------------------
def obtener_psd_MARIO(k, pulso="rectangular", alfa=0.0):
    print("Calculando PSD para M-ario...")
    M = 2**k
    D = k / RB                                          # duración del símbolo
    f, _ = _eje_f(D)
    sigma2 = A**2 * (M**2 - 1) / 12                     # niveles ±A/2, ±3A/2, ...; m_a = 0
    return f, sigma2 * (1 / D) * _P2(f, D, pulso, alfa), []

# ----------------- Estimación a partir de la señal simulada -----------------
def estimar_psd(senal, fs):
    """Estimación de Welch (bilateral, en V^2/Hz) para contrastar con la PSD teórica."""
    f, p = welch(senal, fs, window="hann", nperseg=min(len(senal), 2**15),
                 return_onesided=False, scaling="density")
    return np.fft.fftshift(f), np.fft.fftshift(p)
