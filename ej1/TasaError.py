import numpy as np
from scipy.special import erfc

# ---------------------------------------------------------------
# Pb en función de gamma_b = Eb/eta, con detección óptima (filtro adaptado), ISI nula:
#   Unipolar NRZ / RZ  : Q(sqrt(gamma_b))        (apunte 2.24-2.25 y 5.124)
#   Polar NRZ / RZ     : Q(sqrt(2 gamma_b))      (2.25, 5.134)
#   Manchester         : Q(sqrt(2 gamma_b))      (señales antipodales)
#   AMI                : 3/2 Q(sqrt(gamma_b))    (umbrales en ±A/4; deducción con el mismo método)
#   M-ario             : Pe = 2(1-1/M) Q(sqrt(6 k gamma_b/(M^2-1)))  (2.76, 2.84),  Pb ≈ Pe/k (Gray)
# Cada función devuelve (Eb/N0 [dB], Pb teórica, Pb simulada).
# La simulación opera sobre la variable de decisión (salida del filtro adaptado en el
# instante de muestreo) con ruido gaussiano blanco, umbrales óptimos y código Gray.
# ---------------------------------------------------------------

EBN0_DB = np.arange(0, 20.5, 0.5)
N_SIM = 400_000
rng = np.random.default_rng(1)

def _Q(x):
    return 0.5 * erfc(x / np.sqrt(2))

def _gamma():
    return 10 ** (EBN0_DB / 10)

def _gray(n):
    return n ^ (n >> 1)

# ---- simulaciones binarias: (d/2sigma)^2 = c * gamma_b, distancia entre niveles d = 1 ----
def _sim_unipolar(c):
    g = _gamma(); sim = np.zeros_like(g)
    for i, gi in enumerate(g):
        bits = rng.integers(0, 2, N_SIM)
        sigma = 1 / (2 * np.sqrt(c * gi))
        y = bits + sigma * rng.standard_normal(N_SIM)           # niveles 0 y 1
        sim[i] = np.mean((y > 0.5).astype(int) != bits)         # umbral A/2
    return sim

def _sim_polar(c):
    g = _gamma(); sim = np.zeros_like(g)
    for i, gi in enumerate(g):
        bits = rng.integers(0, 2, N_SIM)
        sigma = 1 / (2 * np.sqrt(c * gi))
        y = (2 * bits - 1) / 2 + sigma * rng.standard_normal(N_SIM)   # niveles ±1/2
        sim[i] = np.mean((y > 0).astype(int) != bits)           # umbral 0
    return sim

def tasa_error_UNRZ():
    print("Calculando Tasa de Error para Unipolar NRZ...")
    return EBN0_DB, np.clip(_Q(np.sqrt(_gamma())), 0, 0.5), _sim_unipolar(1)

def tasa_error_URZ():
    print("Calculando Tasa de Error para Unipolar RZ...")
    return EBN0_DB, np.clip(_Q(np.sqrt(_gamma())), 0, 0.5), _sim_unipolar(1)

def tasa_error_PNRZ():
    print("Calculando Tasa de Error para Polar NRZ...")
    return EBN0_DB, np.clip(_Q(np.sqrt(2 * _gamma())), 0, 0.5), _sim_polar(2)

def tasa_error_PRZ():
    print("Calculando Tasa de Error para Polar RZ...")
    return EBN0_DB, np.clip(_Q(np.sqrt(2 * _gamma())), 0, 0.5), _sim_polar(2)

def tasa_error_MANCHESTER():
    print("Calculando Tasa de Error para Manchester...")
    return EBN0_DB, np.clip(_Q(np.sqrt(2 * _gamma())), 0, 0.5), _sim_polar(2)

def tasa_error_AMI():
    print("Calculando Tasa de Error para AMI...")
    g = _gamma()
    teorico = np.clip(1.5 * _Q(np.sqrt(g)), 0, 0.5)
    sim = np.zeros_like(g)
    for i, gi in enumerate(g):
        bits = rng.integers(0, 2, N_SIM)
        signo = np.where(np.cumsum(bits) % 2 == 1, 1.0, -1.0)           # marcas alternadas
        sigma = 1 / (2 * np.sqrt(gi))                                   # d = 1 entre 0 y ±1
        y = bits * signo + sigma * rng.standard_normal(N_SIM)
        sim[i] = np.mean((np.abs(y) > 0.5).astype(int) != bits)         # umbrales ±A/4
    return EBN0_DB, teorico, sim

def tasa_error_MARIO(k):
    print("Calculando Tasa de Error para M-ario...")
    M = 2**k
    g = _gamma()
    arg = 6 * k * g / (M**2 - 1)
    teorico = np.clip(2 * (1 - 1 / M) * _Q(np.sqrt(arg)) / k, 0, 0.5)
    sim = np.zeros_like(g)
    for i, a in enumerate(arg):
        tx = rng.integers(0, M, N_SIM)
        sigma = 1 / (2 * np.sqrt(a))                                    # separación entre niveles d = 1
        det = np.clip(np.rint(tx + sigma * rng.standard_normal(N_SIM)), 0, M - 1).astype(int)
        x = _gray(tx) ^ _gray(det)
        sim[i] = sum(np.sum((x >> b) & 1) for b in range(k)) / (N_SIM * k)
    return EBN0_DB, teorico, sim
