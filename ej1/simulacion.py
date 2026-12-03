import numpy as np
import graficar
import formatos
import PSD
import TasaError

RB = 1.0                 # Velocidad binaria [bits/s]
SPS = 40                 # Muestras por símbolo (par, para los formatos RZ y Manchester)
N_SIMBOLOS = 200000       # Cantidad de símbolos (la PSD estimada necesita una secuencia larga)

def simular_UNRZ(simbolos, sps, k, pulso, alfa, incluir_TasaError):
    senal = formatos.senal_UNRZ(simbolos, sps, pulso, alfa)
    psd = PSD.obtener_psd_UNRZ(pulso, alfa)
    tasa_error = TasaError.tasa_error_UNRZ() if incluir_TasaError else None
    return senal, psd, tasa_error

def simular_URZ(simbolos, sps, k, pulso, alfa, incluir_TasaError):
    senal = formatos.senal_URZ(simbolos, sps, pulso, alfa)
    psd = PSD.obtener_psd_URZ(pulso, alfa)
    tasa_error = TasaError.tasa_error_URZ() if incluir_TasaError else None
    return senal, psd, tasa_error

def simular_PNRZ(simbolos, sps, k, pulso, alfa, incluir_TasaError):
    senal = formatos.senal_PNRZ(simbolos, sps, pulso, alfa)
    psd = PSD.obtener_psd_PNRZ(pulso, alfa)
    tasa_error = TasaError.tasa_error_PNRZ() if incluir_TasaError else None
    return senal, psd, tasa_error

def simular_PRZ(simbolos, sps, k, pulso, alfa, incluir_TasaError):
    senal = formatos.senal_PRZ(simbolos, sps, pulso, alfa)
    psd = PSD.obtener_psd_PRZ(pulso, alfa)
    tasa_error = TasaError.tasa_error_PRZ() if incluir_TasaError else None
    return senal, psd, tasa_error

def simular_MANCHESTER(simbolos, sps, k, pulso, alfa, incluir_TasaError):
    senal = formatos.senal_MANCHESTER(simbolos, sps, pulso, alfa)
    psd = PSD.obtener_psd_MANCHESTER(pulso, alfa)
    tasa_error = TasaError.tasa_error_MANCHESTER() if incluir_TasaError else None
    return senal, psd, tasa_error

def simular_AMI(simbolos, sps, k, pulso, alfa, incluir_TasaError):
    senal = formatos.senal_AMI(simbolos, sps, pulso, alfa)
    psd = PSD.obtener_psd_AMI(pulso, alfa)
    tasa_error = TasaError.tasa_error_AMI() if incluir_TasaError else None
    return senal, psd, tasa_error

def simular_MARIO(simbolos, sps, k, pulso, alfa, incluir_TasaError):
    senal = formatos.senal_MARIO(simbolos, sps, k, pulso, alfa)
    psd = PSD.obtener_psd_MARIO(k, pulso, alfa)
    tasa_error = TasaError.tasa_error_MARIO(k) if incluir_TasaError else None
    return senal, psd, tasa_error

def simular(formato=1, k=2, pulso=0, alfa=0.0, incluir_TasaError=False):
    tipo_formato = {1: "UNRZ", 2: "URZ", 3: "PNRZ", 4: "PRZ", 5: "MANCHESTER", 6: "AMI", 7: "MARIO"}.get(formato, "Desconocido")
    tipo_pulso = "nyquist" if pulso == 1 else "rectangular"

    # Solo M-ario transmite k bits por símbolo; el resto es binario
    k = k if tipo_formato == "MARIO" else 1
    M = 2**k

    D = k / RB                                          # Duración del símbolo [s]
    fs = SPS / D                                        # Muestras por segundo

    # Arreglo de símbolos enviados (bits, o niveles 0..M-1 en M-ario)
    simbolos = np.random.randint(0, M, N_SIMBOLOS)

    # Vector de tiempo de la señal
    t = np.arange(N_SIMBOLOS * SPS) / fs

    # Simulación de la señal, cálculo de PSD y tasa de error si corresponde
    simuladores = {"UNRZ": simular_UNRZ, "URZ": simular_URZ, "PNRZ": simular_PNRZ, "PRZ": simular_PRZ,
                   "MANCHESTER": simular_MANCHESTER, "AMI": simular_AMI, "MARIO": simular_MARIO}
    if tipo_formato not in simuladores:
        raise ValueError("Formato no válido. Debe ser un valor entre 1 y 7.")
    senal, psd, tasa_error = simuladores[tipo_formato](simbolos, SPS, k, tipo_pulso, alfa, incluir_TasaError)

    # PSD estimada a partir de la señal simulada (para contrastar con la teórica)
    psd_estimada = PSD.estimar_psd(senal, fs)

    # Graficar
    graficar.graficar_senales_PSD(simbolos, senal, t, psd, psd_estimada, tipo_formato, k, tipo_pulso, alfa, SPS)

    if incluir_TasaError:
        graficar.graficar_tasa_error(tasa_error, tipo_formato, k)
