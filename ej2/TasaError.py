import math
import numpy as np

def funcion_Q(x):
    return 0.5 * np.vectorize(math.erfc)(x / np.sqrt(2.0))

def bin_a_gray(n):
    return n ^ (n >> 1)

def gray_a_bin(g, k):
    n = g.copy()
    for shift in range(1, k):
        n ^= (g >> shift)
    return n

def generar_ejes_gamma_b():
    """Genera los vectores de Eb/N0 en dB y lineal para teoría y simulación."""
    eb_n0_db_teo = np.linspace(0, 20, 200)
    eb_n0_teo = 10.0 ** (eb_n0_db_teo / 10.0)

    eb_n0_db_sim = np.arange(0, 21, 2)
    eb_n0_sim = 10.0 ** (eb_n0_db_sim / 10.0)

    return eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim

def generar_datos_tx(k, n_bits=120000):
    """Genera los bits aleatorios y sus índices decimales de símbolo."""
    rng = np.random.default_rng()
    n_sym = max(1000, n_bits // k)
    bits_tx = rng.integers(0, 2, size=(n_sym, k))
    potencias = 2 ** np.arange(k - 1, -1, -1)
    idx_tx = bits_tx @ potencias

    return rng, n_sym, bits_tx, potencias, idx_tx

def tasa_error_MASK(k, fc, n_bits=120000):
    print("Calculando Tasa de Error para M-ASK...")
    M = 2**k

    # 1. Ejes de gamma_b = Eb/N0 (en dB y en escala lineal)
    eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim = generar_ejes_gamma_b()

    # 2. Curva teórica Pb(gamma_b) para M-ASK unipolar
    pm_teo = (2.0 * (M - 1) / M) * funcion_Q(np.sqrt(3.0 * k * eb_n0_teo / ((M - 1) * (2 * M - 1))))
    pb_teo = pm_teo / k

    # 3. Generación de bits y símbolos con mapeo Gray (niveles 0, 1, ..., M-1)
    rng, n_sym, bits_tx, potencias, idx_tx = generar_datos_tx(k, n_bits)
    simbolos_tx = bin_a_gray(idx_tx)

    # Energía promedio por símbolo Es
    Es = (M - 1) * (2 * M - 1) / 6.0

    # 4. Simulación Monte Carlo en canal AWGN para cada gamma_b
    ber_sim = []
    for gamma_b in eb_n0_sim:
        sigma = np.sqrt(Es / (2.0 * k * gamma_b))
        r = simbolos_tx + rng.normal(0.0, sigma, size=n_sym)

        # Decisor por mínima distancia (redondeo a los niveles válidos 0..M-1)
        simbolos_rx = np.clip(np.round(r), 0, M - 1).astype(int)

        # Recuperación de bits y conteo de errores
        idx_rx = gray_a_bin(simbolos_rx, k)
        bits_rx = ((idx_rx[:, None] & potencias) > 0).astype(int)
        ber = np.mean(bits_tx != bits_rx)
        ber_sim.append(ber if ber > 0 else np.nan)

    return eb_n0_db_teo, pb_teo, eb_n0_db_sim, np.array(ber_sim)

def tasa_error_MPSK(k, fc, n_bits=120000):
    print("Calculando Tasa de Error para M-PSK...")
    M = 2**k

    # 1. Ejes de gamma_b = Eb/N0 (en dB y en escala lineal)
    eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim = generar_ejes_gamma_b()

    # 2. Curva teórica Pb(gamma_b) para M-PSK coherente
    if M in (2, 4):
        pb_teo = funcion_Q(np.sqrt(2.0 * eb_n0_teo))
    else:
        pb_teo = (2.0 / k) * funcion_Q(np.sqrt(2.0 * k * eb_n0_teo) * np.sin(np.pi / M))

    # 3. Generación de bits y símbolos sobre el círculo unitario (Es = 1 -> Eb = 1/k)
    rng, n_sym, bits_tx, potencias, idx_tx = generar_datos_tx(k, n_bits)
    simbolos_tx = bin_a_gray(idx_tx)

    fases = 2.0 * np.pi * simbolos_tx / M
    s = np.exp(1j * fases)

    # 4. Simulación Monte Carlo en canal AWGN complejo (en fase y en cuadratura)
    ber_sim = []
    for gamma_b in eb_n0_sim:
        sigma = np.sqrt(1.0 / (2.0 * k * gamma_b))
        ruido = rng.normal(0.0, sigma, size=n_sym) + 1j * rng.normal(0.0, sigma, size=n_sym)
        r = s + ruido

        # Decisor por fase mínima
        if M == 2:
            simbolos_rx = (r.real < 0).astype(int)
        else:
            ang_rx = np.mod(np.angle(r), 2.0 * np.pi)
            simbolos_rx = np.mod(np.round(ang_rx * M / (2.0 * np.pi)), M).astype(int)

        # Recuperación de bits y conteo de errores
        idx_rx = gray_a_bin(simbolos_rx, k)
        bits_rx = ((idx_rx[:, None] & potencias) > 0).astype(int)
        ber = np.mean(bits_tx != bits_rx)
        ber_sim.append(ber if ber > 0 else np.nan)

    return eb_n0_db_teo, pb_teo, eb_n0_db_sim, np.array(ber_sim)

def tasa_error_MFSK(k, fc, n_bits=120000):
    print("Calculando Tasa de Error para M-FSK...")
    M = 2**k

    # 1. Ejes de gamma_b = Eb/N0 (en dB y en escala lineal)
    eb_n0_db_teo, eb_n0_teo, eb_n0_db_sim, eb_n0_sim = generar_ejes_gamma_b()

    # 2. Curva teórica Pb(gamma_b) para M-FSK ortogonal coherente
    if M == 2:
        pb_teo = funcion_Q(np.sqrt(eb_n0_teo))
    else:
        pb_teo = 0.5 * M * funcion_Q(np.sqrt(k * eb_n0_teo))

    # 3. Generación de bits y símbolos (Es = 1 -> Eb = 1/k)
    rng, n_sym, bits_tx, potencias, idx_tx = generar_datos_tx(k, n_bits)

    # 4. Simulación Monte Carlo en M correladores ortogonales
    ber_sim = []
    filas = np.arange(n_sym)
    for gamma_b in eb_n0_sim:
        sigma = np.sqrt(1.0 / (2.0 * k * gamma_b))
        R = rng.normal(0.0, sigma, size=(n_sym, M))
        R[filas, idx_tx] += 1.0  # Energía unitaria en el correlador del tono transmitido

        # Decisor por máxima correlación
        idx_rx = np.argmax(R, axis=1)

        # Recuperación de bits y conteo de errores
        bits_rx = ((idx_rx[:, None] & potencias) > 0).astype(int)
        ber = np.mean(bits_tx != bits_rx)
        ber_sim.append(ber if ber > 0 else np.nan)

    return eb_n0_db_teo, pb_teo, eb_n0_db_sim, np.array(ber_sim)