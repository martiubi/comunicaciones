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
    BER de los bits de mensaje tras decodificar Hamming (7,4), exacta para
    errores de canal independientes con probabilidad alfa.
    pesos[i] = suma, sobre todos los patrones de i errores en 7 bits, de la
    fraccion de bits de mensaje que quedan erroneos despues de decodificar.
    """
    alfa = np.asarray(alfa, dtype=float)
    pesos = (0, 0, 9, 19, 16, 12, 7, 1)
    return sum(w * alfa**i * (1.0 - alfa) ** (7 - i) for i, w in enumerate(pesos))


def _distancia_bits(i, j):
    """Cantidad de bits distintos entre las etiquetas Gray de las posiciones i, j."""
    x = bin_a_gray(i) ^ bin_a_gray(j)
    return sum((x >> b) & 1 for b in range(16))


def alfa_exacta_ask(k, gamma):
    """BER de canal exacta para M-ASK unipolar con mapeo Gray."""
    M = 2**k
    inv_sigma = np.sqrt(2.0 * k * gamma / ((M - 1) * (2 * M - 1) / 6.0))
    pos = np.arange(M)
    total = 0.0
    for d in range(1, M):
        # Suma de bits errados sobre todos los pares (i, j) a distancia d
        i = pos[:-d]
        bits = _distancia_bits(i, i + d)
        todos = 2 * bits.sum()
        # Los pares que terminan en un nivel extremo tienen region abierta
        extremos = bits[0] + bits[-1]
        total = total + (todos * funcion_Q((d - 0.5) * inv_sigma)
                         - (todos - extremos) * funcion_Q((d + 0.5) * inv_sigma))
    return total / (M * k)


def alfa_exacta_psk(k, gamma):
    """BER de canal exacta para M-PSK Gray (integra la densidad de la fase)."""
    M = 2**k
    A = np.sqrt(k * np.asarray(gamma, dtype=float))[:, None]  # sqrt(Es/N0)
    erfc = np.vectorize(math.erfc)
    puntos = max(9, 6400 // M + 1)  # menos puntos por sector cuanto mas angosto
    pos = np.arange(M)
    total = 0.0
    for j in range(1, M):
        th = np.linspace((2 * j - 1) * np.pi / M, (2 * j + 1) * np.pi / M, puntos)
        c = A * np.cos(th)
        f = (np.exp(-A**2) / (2 * np.pi)
             + c / (2 * np.sqrt(np.pi)) * np.exp(-(A * np.sin(th))**2) * erfc(-c))
        p = np.sum((f[:, 1:] + f[:, :-1]) / 2, axis=1) * (th[1] - th[0])
        peso = np.mean(_distancia_bits(pos, (pos + j) % M))
        total = total + p * peso
    return total / k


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


def permutacion(n):
    """Permutacion pseudoaleatoria fija, conocida por transmisor y receptor."""
    return np.random.default_rng(1234).permutation(n)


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
        # Entrelazado: reparte los bits de cada bloque en simbolos distintos
        bits_canal = bits_canal[permutacion(len(bits_canal))]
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

    # Desentrelazado (operacion inversa a la del transmisor)
    ordenados = np.empty_like(bits_canal_rx)
    ordenados[permutacion(n_bits_canal)] = bits_canal_rx
    bits_canal_rx = ordenados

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
    alfa_teo = alfa_exacta_ask(k, gamma_bc_teo)
    pb_teo = calcular_pbe_hamming(alfa_teo) if con_fec else alfa_teo

    # 2. Preparación de símbolos con codificación Gray y energía promedio Es
    rng, n_sym, bits_info, n_bits_canal, potencias, idx_tx = generar_datos_tx(k, con_fec, n_bits)
    simbolos_tx = gray_a_bin(idx_tx, k)  # posicion cuya etiqueta Gray son los datos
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
        idx_rx = bin_a_gray(simbolos_rx)  # posicion detectada -> etiqueta Gray (datos)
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

    # 1. Curva teórica exacta
    gamma_bc_teo = Rc * eb_n0_teo
    alfa_teo = alfa_exacta_psk(k, gamma_bc_teo)
    pb_teo = calcular_pbe_hamming(alfa_teo) if con_fec else alfa_teo

    # 2. Preparación de símbolos complejos con mapeo Gray sobre el círculo unitario
    rng, n_sym, bits_info, n_bits_canal, potencias, idx_tx = generar_datos_tx(k, con_fec, n_bits)
    simbolos_tx = gray_a_bin(idx_tx, k)  # posicion cuya etiqueta Gray son los datos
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
        idx_rx = bin_a_gray(simbolos_rx)  # posicion detectada -> etiqueta Gray (datos)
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
    for gamma_b in eb_n0_sim:
        gamma_bc = Rc * gamma_b
        sigma = np.sqrt(1.0 / (2.0 * k * gamma_bc))

        # Salida de los M correladores, por tandas para no agotar la memoria
        idx_rx = np.empty(n_sym, dtype=int)
        tanda = max(1, 2_000_000 // M)
        for ini in range(0, n_sym, tanda):
            enviados = idx_tx[ini:ini + tanda]
            R = rng.normal(0.0, sigma, size=(len(enviados), M))
            R[np.arange(len(enviados)), enviados] += 1.0
            # Decisor por máxima correlación
            idx_rx[ini:ini + tanda] = np.argmax(R, axis=1)
        bits_rx = recuperar_bits_info(idx_rx, potencias, n_bits_canal, con_fec)

        ber = np.mean(bits_info != bits_rx)
        ber_sim.append(ber if ber > 0 else np.nan)

    return eb_n0_db_teo, pb_teo, eb_n0_db_sim, np.array(ber_sim)