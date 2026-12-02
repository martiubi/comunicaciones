import numpy as np
import graficar as graficar
import modulaciones as modulaciones
import PSD as PSD
import TasaError as TasaError

def simular_MASK(senal_base, sps, t, k, fc, fs, incluir_TasaError):

    # Calculo de la señal modulada
    senal_modulada = modulaciones.senal_MASK(senal_base, t, fc)

    # Cálculo de la Densidad Espectral de Potencia (PSD)
    psd = PSD.obtener_psd_MASK(k, fc)

    # Cálculo de la Tasa de Error si se ha seleccionado la opción
    tasa_error = None
    if incluir_TasaError:
        tasa_error = TasaError.tasa_error_MASK(k, fc)

    return senal_modulada, psd, tasa_error

def simular_MFSK(senal_base, sps, t, k, fc, fs, incluir_TasaError):

    # Calculo de la señal modulada
    senal_modulada = modulaciones.senal_MFSK(senal_base, t, k, fc, fs)

    # Cálculo de la Densidad Espectral de Potencia (PSD)
    psd = PSD.obtener_psd_MFSK(k, fc)

    # Cálculo de la Tasa de Error si se ha seleccionado la opción
    tasa_error = None
    if incluir_TasaError:
        tasa_error = TasaError.tasa_error_MFSK(k, fc)

    return senal_modulada, psd, tasa_error

def simular_MPSK(senal_base, sps, t, k, fc, fs, incluir_TasaError):

    # Calculo de la señal modulada
    senal_modulada = modulaciones.senal_MPSK(senal_base, t, k, fc)

    # Cálculo de la Densidad Espectral de Potencia (PSD)
    psd = PSD.obtener_psd_MPSK(k, fc)

    # Cálculo de la Tasa de Error si se ha seleccionado la opción
    tasa_error = None
    if incluir_TasaError:
        tasa_error = TasaError.tasa_error_MPSK(k, fc)

    return senal_modulada, psd, tasa_error

def simular(modulacion=1, k=1, fc=1, incluir_TasaError=False):
    M = 2**k

    # Arreglo de simbolos enviados sin modular (120.000 simbolos para calcular la tasa de error con precision)
    simbolos_totales = np.random.randint(0, M, 100)

    Rs = 1                                              # Tasa de símbolos (símbolos por segundo)
    fs = 20 * fc                                        # Muestras por segundo (20 muestras por ciclo de portadora)
    sps = int(fs / Rs)                                  # Muestras por símbolo

    # Vector de tiempo para la señal base y la señal modulada
    t = np.arange(len(simbolos_totales) * sps) / fs
    
    # Vector de tiempo para la señal base
    senal_base = np.repeat(simbolos_totales, sps)

    tipo_modulacion = {1: "MASK", 2: "MFSK", 3: "MPSK"}.get(modulacion, "Desconocida")

    # Simulación de la señal modulada, cálculo de PSD y tasa de error si corresponde
    if tipo_modulacion == "MASK": # MASK
        senal_modulada, psd, tasa_error = simular_MASK(senal_base, sps, t, k, fc, fs,incluir_TasaError)
    elif tipo_modulacion == "MFSK": # MFSK
        senal_modulada, psd, tasa_error = simular_MFSK(senal_base, sps, t, k, fc, fs, incluir_TasaError)
    elif tipo_modulacion == "MPSK": # MPSK
        senal_modulada, psd, tasa_error = simular_MPSK(senal_base, sps, t, k, fc, fs, incluir_TasaError)
    else:
        raise ValueError("Tipo de modulación no válido. Debe ser 1 (MASK), 2 (MFSK) o 3 (MPSK).")

    # Graficar
    graficar.graficar_senales_PSD(senal_base, senal_modulada, t, psd, tasa_error, tipo_modulacion, k, fc)

    if incluir_TasaError:
        graficar.graficar_tasa_error(tasa_error, tipo_modulacion, k, fc)

    graficar.mostrar()