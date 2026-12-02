import numpy as np
import graficar as graficar
import modulaciones as modulaciones
import PSD as PSD
import TasaError as TasaError


# ==============================================================================
# SECCIÓN 1: CONSTANTES DE CODIFICACIÓN DE CANAL — HAMMING (7, 4)
# ==============================================================================
# Matriz generadora sistemática G = [I_4 | P] (dimensiones 4x7).
# Transforma cada bloque de 4 bits de información en una palabra código de 7 bits
# (los primeros 4 bits son el mensaje original y los últimos 3 son de paridad).
G_HAMMING = np.array([
    [1, 0, 0, 0, 1, 1, 0],
    [0, 1, 0, 0, 1, 0, 1],
    [0, 0, 1, 0, 0, 1, 1],
    [0, 0, 0, 1, 1, 1, 1]
], dtype=int)


# ==============================================================================
# SECCIÓN 2: CODIFICACIÓN DE CANAL (FEC)
# ==============================================================================

def codificar_hamming_7_4(simbolos, k):
    """
    Codifica un vector de símbolos M-arios (valores entre 0 y 2^k - 1) utilizando
    el código de bloque lineal Hamming (7, 4):
      1. Convierte cada símbolo decimal a su representación binaria de k bits.
      2. Agrupa el flujo de bits en bloques de 4 y los multiplica por G (mod 2),
         generando palabras de 7 bits (expansión 7/4).
      3. Reagrupa los bits codificados nuevamente en símbolos de k bits para
         entregarlos al modulador.
    """
    # 1. Desempaquetar símbolos (N_sym,) -> matriz de bits (N_sym, k) -> vector plano
    potencias = 2 ** np.arange(k - 1, -1, -1)
    bits = ((simbolos[:, None] & potencias) > 0).astype(int).ravel()

    # Relleno con ceros si la cantidad total de bits no es múltiplo de 4
    resto_4 = len(bits) % 4
    if resto_4 != 0:
        bits = np.pad(bits, (0, 4 - resto_4))

    # 2. Codificación matricial en aritmética módulo 2: bloques de 4 -> 7 bits
    bloques_4 = bits.reshape(-1, 4)
    bloques_7 = (bloques_4 @ G_HAMMING) % 2
    bits_cod = bloques_7.ravel()

    # Relleno preventivo si la longitud codificada no es divisible por k
    resto_k = len(bits_cod) % k
    if resto_k != 0:
        bits_cod = np.pad(bits_cod, (0, k - resto_k))

    # 3. Reagrupar de a k bits y convertir nuevamente a índices decimales (0..M-1)
    bits_cod_sym = bits_cod.reshape(-1, k)
    simbolos_cod = bits_cod_sym @ potencias

    return simbolos_cod


# ==============================================================================
# SECCIÓN 3: PIPELINES DE SIMULACIÓN POR TIPO DE MODULACIÓN
# ==============================================================================
# Cada función ejecuta las tres etapas propias de la modulación elegida:
#   1. Generación de la onda pasabanda en el tiempo (usando senal_canal).
#   2. Cálculo analítico de la Densidad Espectral de Potencia (PSD) a tasa Rs_canal.
#   3. Cálculo teórico y Monte Carlo de la Tasa de Error de Bit (BER) si se solicitó.

def simular_MASK(senal_canal, t, k, fc, incluir_TasaError, Rs_canal, con_fec):
    senal_modulada = modulaciones.senal_MASK(senal_canal, t, fc)
    psd = PSD.obtener_psd_MASK(k, fc, Rs_canal)

    tasa_error = None
    if incluir_TasaError:
        tasa_error = TasaError.tasa_error_MASK(k, fc, con_fec)

    return senal_modulada, psd, tasa_error


def simular_MFSK(senal_canal, t, k, fc, fs, incluir_TasaError, Rs_canal, con_fec):
    senal_modulada = modulaciones.senal_MFSK(senal_canal, t, k, fc, fs)
    psd = PSD.obtener_psd_MFSK(k, fc, Rs_canal)

    tasa_error = None
    if incluir_TasaError:
        tasa_error = TasaError.tasa_error_MFSK(k, fc, con_fec)

    return senal_modulada, psd, tasa_error


def simular_MPSK(senal_canal, t, k, fc, incluir_TasaError, Rs_canal, con_fec):
    senal_modulada = modulaciones.senal_MPSK(senal_canal, t, k, fc)
    psd = PSD.obtener_psd_MPSK(k, fc, Rs_canal)

    tasa_error = None
    if incluir_TasaError:
        tasa_error = TasaError.tasa_error_MPSK(k, fc, con_fec)

    return senal_modulada, psd, tasa_error


# ==============================================================================
# SECCIÓN 4: FUNCIÓN PRINCIPAL DE ORQUESTACIÓN
# ==============================================================================

def simular(modulacion=1, k=1, fc=1, incluir_TasaError=False, con_fec=False):
    """
    Coordina la simulación completa del sistema de comunicaciones digitales:
      - Genera la secuencia de símbolos de información y, si con_fec=True, aplica
        codificación de canal Hamming (7,4), aumentando la velocidad de símbolo
        en el canal a Rs_canal = Rs / Rc = (7/4) * Rs.
      - Mantiene senal_base sin codificar para visualizar los datos originales,
        mientras que senal_canal alimenta al modulador y a la PSD.
      - Despliega las ventanas de gráficos en simultáneo al finalizar.
    """
    M = 2**k

    # Secuencia de 100 símbolos de información (100 s a Rs = 1 símb/s).
    # Nota: Se usan 100 símbolos para optimizar RAM en el dominio del tiempo;
    # el módulo TasaError genera internamente 120.000 bits para Monte Carlo.
    simbolos_totales = np.random.randint(0, M, 100)

    # Configuración de tasa de código (Rc) y codificación de canal opcional
    if con_fec:
        Rc = 4.0 / 7.0
        simbolos_canal = codificar_hamming_7_4(simbolos_totales, k)
    else:
        Rc = 1.0
        simbolos_canal = simbolos_totales

    # Parámetros temporales y de muestreo
    Rs = 1.0                    # Tasa de símbolos de información (símb/s)
    Rs_canal = Rs / Rc          # Tasa de símbolos en el canal (1.0 sin FEC | 1.75 con FEC)
    fs = 20 * fc                # Frecuencia de muestreo (20 muestras por ciclo de portadora)
    sps = int(fs / Rs)          # Muestras por símbolo de información

    # Vector de tiempo común (100 segundos)
    t = np.arange(len(simbolos_totales) * sps) / fs

    # 1. Señal banda base original (sin codificar, para el gráfico superior)
    senal_base = np.repeat(simbolos_totales, sps)

    # 2. Señal de canal expandida sobre t mediante indexación temporal directa
    #    (evita errores de redondeo cuando sps * Rc no es un número entero)
    idx_tiempo = np.minimum((t * Rs_canal).astype(int), len(simbolos_canal) - 1)
    senal_canal = simbolos_canal[idx_tiempo]

    # Selección de la modulación y ejecución del pipeline correspondiente
    tipo_modulacion = {1: "MASK", 2: "MFSK", 3: "MPSK"}.get(modulacion, "Desconocida")

    if tipo_modulacion == "MASK":
        senal_modulada, psd, tasa_error = simular_MASK(senal_canal, t, k, fc, incluir_TasaError, Rs_canal, con_fec)
    elif tipo_modulacion == "MFSK":
        senal_modulada, psd, tasa_error = simular_MFSK(senal_canal, t, k, fc, fs, incluir_TasaError, Rs_canal, con_fec)
    elif tipo_modulacion == "MPSK":
        senal_modulada, psd, tasa_error = simular_MPSK(senal_canal, t, k, fc, incluir_TasaError, Rs_canal, con_fec)
    else:
        raise ValueError("Tipo de modulación no válido. Debe ser 1 (MASK), 2 (MFSK) o 3 (MPSK).")

    # Renderizado de figuras y despliegue simultáneo en pantalla
    graficar.graficar_senales_PSD(senal_base, senal_modulada, t, psd, tasa_error, tipo_modulacion, k, fc)

    if incluir_TasaError:
        graficar.graficar_tasa_error(tasa_error, tipo_modulacion, k, fc)

    graficar.mostrar()