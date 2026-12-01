import numpy as np

def senal_MASK(simbolos_totales, sps, t, k, fc):
    print("Generando señal modulada M-ASK...")
    return None

def senal_MFSK(simbolos_totales, sps, t, k, fc):
    dt = t[1] - t[0]
    delta_f = 1.0  # Separación ortogonal igual a Rs = 1 Hz (o fc / 2 si k es pequeño)
    
    frecuencias = fc + (simbolos_totales * delta_f)
    senal_base_frec = np.repeat(frecuencias, sps)
    
    fase = 2 * np.pi * np.cumsum(senal_base_frec) * dt
    senal_modulada = np.sin(fase)
    
    return senal_modulada

def senal_MPSK(simbolos_totales, sps, t, k, fc):
    print("Generando señal modulada M-PSK...")
    return None