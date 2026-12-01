import numpy as np
from scipy.signal import welch

def obtener_psd_MASK(k, fc):
    print("Calculando PSD para M-ASK...")
    return None

def obtener_psd_MFSK(k, fc):
    M = 2**k
    Rs = 1
    delta_f = 1.0
    f_max = fc + (M - 1) * delta_f
    
    # Muestreo suficiente para evitar aliasing en la estimación espectral
    fs = max(20 * fc, int(10 * f_max))
    sps = int(fs / Rs)
    dt = 1 / fs
    
    # Secuencia larga (1000 símbolos) para obtener una PSD suave
    simbolos = np.random.randint(0, M, 1000)
    frecuencias = fc + (simbolos * delta_f)
    senal_frec = np.repeat(frecuencias, sps)
    
    fase = 2 * np.pi * np.cumsum(senal_frec) * dt
    senal = np.sin(fase)
    
    f, Pxx = welch(senal, fs=fs, nperseg=min(len(senal), sps * 8))
    return f, Pxx

def obtener_psd_MPSK(k, fc):
    print("Calculando PSD para M-PSK...")
    return None