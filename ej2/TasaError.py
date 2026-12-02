import math
import numpy as np

# ==============================================================================
# SECCIÓN 1: CONSTANTES DEL CÓDIGO CORRECTOR DE ERRORES — HAMMING (7, 4)
# ==============================================================================
# Código de bloque lineal y sistemático con:
#   - kc = 4 bits de mensaje (información)
#   - n  = 7 bits codificados (4 de mensaje + 3 de paridad)
#   - Rc = 4/7 (tasa de código)
#   - d_min = 3 -> corrige t = 1 error por bloque de 7 bits.

# Matriz generadora G = [I_4 | P] (dimensiones 4x7)
# Multiplica bloques de 4 bits de mensaje para generar palabras código de 7 bits.
G_HAMMING = np.array([
    [1, 0, 0, 0, 1, 1, 0],
    [0, 1, 0, 0, 1, 0, 1],
    [0, 0, 1, 0, 0, 1, 1],
    [0, 0, 0, 1, 1, 1, 1]
], dtype=int)

# Matriz de control de paridad H = [P^T | I_3] (dimensiones 3x7)
# Cumple que G @ H^T = 0 (mod 2) para cualquier palabra código válida.
H_HAMMING = np.array([
    [1, 1, 0, 1, 1, 0, 0],
    [1, 0, 1, 1, 0, 1, 0],
    [0, 1, 1, 1, 0, 0, 1]
], dtype=int)

# Tabla de búsqueda (Look-Up Table) de síndromes:
# El síndrome s = (r @ H^T) % 2 tiene 3 bits y se convierte a entero (0 a 7).
# Cada índice indica la posición (0 a 6) del bit erróneo a invertir (-1 = sin error).
TABLA_SINDROMES = np.array([-1, 6, 5, 2, 4, 1, 0, 3])


# ==============================================================================
# SECCIÓN 2: FUNCIONES MATEMÁTICAS Y CODIFICACIÓN (GRAY Y HAMMING)
# ==============================================================================

def funcion_Q(x):
    """
    Calcula la función Q(x), que representa la cola superior de una distribución
    gaussiana estándar N(0, 1): Q(x) = 0.5 * erfc(x / sqrt(2)).
    """
    x_arr = np.asarray(x, dtype=float)
    return 0.5 * np.vectorize(math.erfc)(x_arr / np.sqrt(2.0))


def bin_a_gray(n):
    """
    Convierte índices en binario natural a código Gray.
    Garantiza que símbolos adyacentes en amplitud o fase difieran en un solo bit.
    """
    return n ^ (n >> 1)


def gray_a_bin(g, k):
    """
    Convierte índices recibidos en código Gray nuevamente a binario natural
    mediante desplazamientos sucesivos XOR (opera sobre palabras de k bits).
    """
    n = g.copy()
    for shift in range(1, k):
        n ^= (g >> shift)
    return n


def calcular_pbe_hamming(alfa):
    """
    Calcula la probabilidad teórica de error de bit decodificado (Pbe) para
    Hamming (7,4) a partir de la probabilidad de error crudo del canal (alfa).

    Como el código corrige cualquier bloque con 0 o 1 error, los errores en el
    mensaje ocurren únicamente cuando caen i >= 2 errores en un bloque de 7 bits:
        Pbe = (1/7) * sum_{i=2}^{7} i * C(7, i) * alfa^i * (1 - alfa)^(7 - i)
    """
    pbe = np.zeros_like(alfa, dtype=float)
    for i in range(2, 8):
        comb = math.comb(7, i)
        pbe += (i / 7.0) * comb * (alfa**i) * ((1.0 - alfa) ** (7 - i))
    return pbe


# ==============================================================================
# SECCIÓN 3: AUXILIARES DE SIMULACIÓN MONTE CARLO (EJES, TX Y RX)
# ==============================================================================

def generar_ejes_gamma_b():
    """
    Genera los vectores de relación energía por bit a densidad espectral de ruido
    (gamma_b = Eb / N0) tanto en decibeles (dB) como en escala lineal:
      - Eje teórico: 200 puntos continuos entre 0 y 20 dB para trazar la curva suave.
      - Eje simulado: pasos discretos cada 2 dB para evaluar por Monte Carlo.
    """
    eb_n0_db_teo = np.linspace(0, 20, 200)
    eb_n0_teo = 10.0 ** (eb_n0_db_teo / 10.0)

    eb_n0_db_sim = np.arange(0, 21, 2)
    eb_n0_sim = 10.0 ** (eb_n0_db_sim / 10.0)

    return eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim


def generar_datos_tx(k, con_fec=False, n_bits=500000):
    """
    Prepara la secuencia de transmisión para Monte Carlo:
      1. Genera bits aleatorios de información en bloques de 4 bits.
      2. Si con_fec=True, aplica la matriz G de Hamming (7,4) (expande 4 -> 7 bits).
      3. Agrupa los bits de canal en símbolos M-arios de k = log2(M) bits.
    """
    rng = np.random.default_rng()

    # Asegura una cantidad de bits de información múltiplo de 4
    n_bloques = max(1000, n_bits // 4)
    bits_info = rng.integers(0, 2, size=4 * n_bloques)

    # Codificación de canal (opcional)
    if con_fec:
        bits_canal = (bits_info.reshape(-1, 4) @ G_HAMMING % 2).ravel()
    else:
        bits_canal = bits_info

    # Relleno (padding) mínimo al final si la longitud no es divisible por k
    n_bits_canal = len(bits_canal)
    pad = (-n_bits_canal) % k
    bits_padded = np.pad(bits_canal, (0, pad)) if pad > 0 else bits_canal

    # Conversión de cada fila de k bits a su índice decimal (0 .. M-1)
    potencias = 2 ** np.arange(k - 1, -1, -1)
    idx_tx = bits_padded.reshape(-1, k) @ potencias
    n_sym = len(idx_tx)

    return rng, n_sym, bits_info, n_bits_canal, potencias, idx_tx


def recuperar_bits_info(idx_rx, potencias, n_bits_canal, con_fec=False):
    """
    Convierte los índices de símbolos demodulados nuevamente a bits y,
    si con_fec=True, ejecuta el decodificador de Hamming (7,4) por síndromes:
      1. Calcula el síndrome s = r @ H^T (mod 2) para cada bloque de 7 bits.
      2. Si s != 0, localiza el bit erróneo en TABLA_SINDROMES y lo invierte.
      3. Descarta los 3 bits de paridad y devuelve los 4 bits de mensaje.
    """
    # Desempaqueta cada símbolo entero en k bits y recorta el padding final
    bits_canal_rx = ((idx_rx[:, None] & potencias) > 0).astype(int).ravel()[:n_bits_canal]

    if not con_fec:
        return bits_canal_rx

    # Reorganiza en palabras de 7 bits y calcula sus síndromes en base decimal (0..7)
    bloques_7 = bits_canal_rx.reshape(-1, 7).copy()
    sindromes = ((bloques_7 @ H_HAMMING.T) % 2) @ np.array([4, 2, 1])
    pos_error = TABLA_SINDROMES[sindromes]

    # Corrige los bloques donde se detectó un error (síndrome distinto de 0)
    con_error = pos_error >= 0
    filas_err = np.where(con_error)[0]
    bloques_7[filas_err, pos_error[con_error]] ^= 1

    # Extrae únicamente los primeros 4 bits sistemáticos (mensaje recuperado)
    return bloques_7[:, :4].ravel()


# ==============================================================================
# SECCIÓN 4: CÁLCULO Y SIMULACIÓN DE TASA DE ERROR (M-ASK, M-PSK, M-FSK)
# ==============================================================================
# Nota: La simulación opera en el espacio de señal equivalente en banda base
# (1 muestra por símbolo), donde la salida del receptor óptimo con filtro
# adaptado tiene exactamente la misma estadística de ruido que en pasabanda,
# por lo que el parámetro fc no afecta las curvas de BER.

def tasa_error_MASK(k, fc, con_fec=False, n_bits=120000):
    """
    Calcula la curva teórica y la simulación Monte Carlo de BER para M-ASK
    unipolar (niveles 0, 1, ..., M-1) con detección coherente.
    """
    print("Calculando Tasa de Error para M-ASK...")
    M = 2**k
    Rc = (4.0 / 7.0) if con_fec else 1.0

    eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim = generar_ejes_gamma_b()

    # 1. Curva teórica: con FEC, la energía por bit transmitido cae a gamma_bc = Rc * gamma_b
    gamma_bc_teo = Rc * eb_n0_teo
    pm_teo = (2.0 * (M - 1) / M) * funcion_Q(np.sqrt(3.0 * k * gamma_bc_teo / ((M - 1) * (2 * M - 1))))
    alfa_teo = np.clip(pm_teo / k, 0.0, 0.5)
    pb_teo = calcular_pbe_hamming(alfa_teo) if con_fec else alfa_teo

    # 2. Preparación de símbolos con codificación Gray y energía promedio Es
    rng, n_sym, bits_info, n_bits_canal, potencias, idx_tx = generar_datos_tx(k, con_fec, n_bits)
    simbolos_tx = bin_a_gray(idx_tx)
    Es = (M - 1) * (2 * M - 1) / 6.0

    # 3. Simulación Monte Carlo en canal AWGN unidimensional (1D)
    ber_sim = []
    for gamma_b in eb_n0_sim:
        gamma_bc = Rc * gamma_b
        sigma = np.sqrt(Es / (2.0 * k * gamma_bc))  # Desvío estándar del ruido: sqrt(N0 / 2)

        # Canal AWGN
        r = simbolos_tx + rng.normal(0.0, sigma, size=n_sym)

        # Decisor por mínima distancia euclidiana (redondeo a los niveles 0..M-1)
        simbolos_rx = np.clip(np.round(r), 0, M - 1).astype(int)

        # Demapeo Gray -> Decodificación Hamming -> Conteo de errores de bit
        idx_rx = gray_a_bin(simbolos_rx, k)
        bits_rx = recuperar_bits_info(idx_rx, potencias, n_bits_canal, con_fec)

        ber = np.mean(bits_info != bits_rx)
        ber_sim.append(ber if ber > 0 else np.nan)

    return eb_n0_db_teo, pb_teo, eb_n0_db_sim, np.array(ber_sim)


def tasa_error_MPSK(k, fc, con_fec=False, n_bits=120000):
    """
    Calcula la curva teórica y la simulación Monte Carlo de BER para M-PSK
    sobre el círculo unitario (Es = 1) con demodulación coherente.
    """
    print("Calculando Tasa de Error para M-PSK...")
    M = 2**k
    Rc = (4.0 / 7.0) if con_fec else 1.0

    eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim = generar_ejes_gamma_b()

    # 1. Curva teórica (exacta para BPSK/QPSK, aproximación de vecinos cercanos para M >= 8)
    gamma_bc_teo = Rc * eb_n0_teo
    if M in (2, 4):
        alfa_teo = funcion_Q(np.sqrt(2.0 * gamma_bc_teo))
    else:
        alfa_teo = (2.0 / k) * funcion_Q(np.sqrt(2.0 * k * gamma_bc_teo) * np.sin(np.pi / M))
    alfa_teo = np.clip(alfa_teo, 0.0, 0.5)
    pb_teo = calcular_pbe_hamming(alfa_teo) if con_fec else alfa_teo

    # 2. Preparación de símbolos complejos con mapeo Gray sobre el círculo unitario
    rng, n_sym, bits_info, n_bits_canal, potencias, idx_tx = generar_datos_tx(k, con_fec, n_bits)
    simbolos_tx = bin_a_gray(idx_tx)
    s = np.exp(1j * (2.0 * np.pi * simbolos_tx / M))

    # 3. Simulación Monte Carlo en canal AWGN bidimensional (en fase I y cuadratura Q)
    ber_sim = []
    for gamma_b in eb_n0_sim:
        gamma_bc = Rc * gamma_b
        sigma = np.sqrt(1.0 / (2.0 * k * gamma_bc))  # Es = 1 => Eb_canal = 1 / (k * Rc)

        # Ruido gaussiano independiente en I y en Q
        ruido = rng.normal(0.0, sigma, size=n_sym) + 1j * rng.normal(0.0, sigma, size=n_sym)
        r = s + ruido

        # Decisor por sector angular mínimo
        if M == 2:
            simbolos_rx = (r.real < 0).astype(int)
        else:
            ang_rx = np.mod(np.angle(r), 2.0 * np.pi)
            simbolos_rx = np.mod(np.round(ang_rx * M / (2.0 * np.pi)), M).astype(int)

        # Demapeo Gray -> Decodificación Hamming -> Conteo de errores de bit
        idx_rx = gray_a_bin(simbolos_rx, k)
        bits_rx = recuperar_bits_info(idx_rx, potencias, n_bits_canal, con_fec)

        ber = np.mean(bits_info != bits_rx)
        ber_sim.append(ber if ber > 0 else np.nan)

    return eb_n0_db_teo, pb_teo, eb_n0_db_sim, np.array(ber_sim)


def tasa_error_MFSK(k, fc, con_fec=False, n_bits=120000):
    """
    Calcula la curva teórica y la simulación Monte Carlo de BER para M-FSK
    ortogonal coherente (M correladores independientes con Es = 1).
    """
    print("Calculando Tasa de Error para M-FSK...")
    M = 2**k
    Rc = (4.0 / 7.0) if con_fec else 1.0

    eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim = generar_ejes_gamma_b()

    # 1. Curva teórica (exacta para BFSK, cota de la unión para M >= 4)
    gamma_bc_teo = Rc * eb_n0_teo
    if M == 2:
        alfa_teo = funcion_Q(np.sqrt(gamma_bc_teo))
    else:
        alfa_teo = 0.5 * M * funcion_Q(np.sqrt(k * gamma_bc_teo))
    alfa_teo = np.clip(alfa_teo, 0.0, 0.5)
    pb_teo = calcular_pbe_hamming(alfa_teo) if con_fec else alfa_teo

    # 2. Preparación de índices de tonos ortogonales (no requiere código Gray)
    rng, n_sym, bits_info, n_bits_canal, potencias, idx_tx = generar_datos_tx(k, con_fec, n_bits)

    # 3. Simulación Monte Carlo en M dimensiones ortogonales
    ber_sim = []
    filas = np.arange(n_sym)
    for gamma_b in eb_n0_sim:
        gamma_bc = Rc * gamma_b
        sigma = np.sqrt(1.0 / (2.0 * k * gamma_bc))

        # Salida de los M correladores: todos reciben ruido, solo el tono enviado suma +1
        R = rng.normal(0.0, sigma, size=(n_sym, M))
        R[filas, idx_tx] += 1.0

        # Decisor por máxima correlación (elige el tono de mayor energía)
        idx_rx = np.argmax(R, axis=1)
        bits_rx = recuperar_bits_info(idx_rx, potencias, n_bits_canal, con_fec)

        ber = np.mean(bits_info != bits_rx)
        ber_sim.append(ber if ber > 0 else np.nan)

    return eb_n0_db_teo, pb_teo, eb_n0_db_sim, np.array(ber_sim)