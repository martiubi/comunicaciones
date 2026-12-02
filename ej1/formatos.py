import numpy as np
from scipy.signal import fftconvolve

# ---------------------------------------------------------------
# Formatos de señal en banda base (apunte, sec. 1.5, figura 1.11):
#   Unipolar NRZ / RZ : a_k = 0, A
#   Polar NRZ / RZ    : a_k = ±A/2
#   AMI (bipolar)     : 0 lógico -> 0 ; 1 lógico -> +A/2, -A/2 alternados
#   Manchester        : a_k = ±A/2, pulso de medio período positivo y medio negativo
#   M-ario            : a_k = ±A/2, ±3A/2, ..., ±(M-1)A/2
# Pulsos: rectangular (NRZ: tau = D, RZ: tau = D/2) o de Nyquist (coseno
# realzado con roll-off alfa, sec. 3.1; alfa = 0 es el pulso sinc(r t)).
# ---------------------------------------------------------------

A = 1.0                 # amplitud pico a pico de referencia
SPAN_NYQUIST = 8        # símbolos a cada lado en que se trunca la cola del pulso de Nyquist

# ------------------------------ pulsos ------------------------------
def pulso_rectangular(sps, duty=1.0):
    """p(t) = 1 para 0 <= t < duty*D (duty = 1 -> NRZ, duty = 1/2 -> RZ)."""
    p = np.zeros(sps)
    p[:int(round(sps * duty))] = 1.0
    return p

def pulso_manchester(sps):
    """Primera mitad +1, segunda mitad -1."""
    h = sps // 2
    return np.concatenate([np.ones(h), -np.ones(sps - h)])

def pulso_nyquist(sps, alfa, span=SPAN_NYQUIST):
    """Coseno realzado: p(t) = sinc(t/D) cos(pi*alfa*t/D) / (1 - (2*alfa*t/D)^2). alfa = 0 -> sinc."""
    t = np.arange(-span * sps, span * sps + 1) / sps        # tiempo en unidades de D
    if alfa == 0:
        return np.sinc(t)
    den = 1 - (2 * alfa * t)**2
    singular = np.abs(den) < 1e-9
    den[singular] = 1.0
    p = np.sinc(t) * np.cos(np.pi * alfa * t) / den
    p[singular] = (np.pi / 4) * np.sinc(1 / (2 * alfa))      # límite en t = ±D/(2 alfa)
    return p

def _conformar(amplitudes, sps, pulso, alfa, duty=1.0, manchester=False):
    """Sustituye cada amplitud a_k por a_k * p(t - kD)."""
    N = len(amplitudes)
    if pulso == "nyquist":
        imp = np.zeros(N * sps)
        imp[sps // 2::sps] = amplitudes                      # impulsos en el centro de cada intervalo
        p = pulso_nyquist(sps, alfa)
        return fftconvolve(imp, p)[len(p) // 2: len(p) // 2 + N * sps]
    imp = np.zeros(N * sps)
    imp[::sps] = amplitudes                                  # impulsos al inicio de cada intervalo
    p = pulso_manchester(sps) if manchester else pulso_rectangular(sps, duty)
    return fftconvolve(imp, p)[:N * sps]

# ------------------------------ formatos ------------------------------
def senal_UNRZ(simbolos, sps, pulso="rectangular", alfa=0.0):
    print("Generando señal Unipolar NRZ...")
    return _conformar(A * simbolos, sps, pulso, alfa, duty=1.0)

def senal_URZ(simbolos, sps, pulso="rectangular", alfa=0.0):
    print("Generando señal Unipolar RZ...")
    return _conformar(A * simbolos, sps, "rectangular", 0.0, duty=0.5)

def senal_PNRZ(simbolos, sps, pulso="rectangular", alfa=0.0):
    print("Generando señal Polar NRZ...")
    return _conformar((2 * simbolos - 1) * A / 2, sps, pulso, alfa, duty=1.0)

def senal_PRZ(simbolos, sps, pulso="rectangular", alfa=0.0):
    print("Generando señal Polar RZ...")
    return _conformar((2 * simbolos - 1) * A / 2, sps, "rectangular", 0.0, duty=0.5)

def senal_MANCHESTER(simbolos, sps, pulso="rectangular", alfa=0.0):
    print("Generando señal Manchester...")
    return _conformar((2 * simbolos - 1) * A / 2, sps, "rectangular", 0.0, manchester=True)

def senal_AMI(simbolos, sps, pulso="rectangular", alfa=0.0):
    print("Generando señal AMI...")
    signo = np.where(np.cumsum(simbolos) % 2 == 1, 1.0, -1.0)    # unos alternados + / -
    return _conformar(simbolos * signo * A / 2, sps, "rectangular", 0.0, duty=1.0)

def senal_MARIO(simbolos, sps, k, pulso="rectangular", alfa=0.0):
    print("Generando señal M-aria...")
    M = 2**k
    return _conformar((2 * simbolos - (M - 1)) * A / 2, sps, pulso, alfa, duty=1.0)
