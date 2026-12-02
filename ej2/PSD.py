import numpy as np
from scipy.signal import welch

def obtener_psd_MASK(k, fc, r=1.0):
    """
    Calcula la PSD para un esquema de modulación M-ASK. Para esto, definimos el vector de frecuencias f de -150hz a 150hz
    y calculamos la componente continua y discreta de la PSD por separado segun la formula de la teoria.

    Glp = [(M^2 - 1) / 12r] * sinc(f/r)^2 + [(M^2 - 1) / 4] * delta(f)
    """
    
    M = 2**k

    # Vector de frecuencias para la PSD
    f_lim = 150.0
    f = np.linspace(-f_lim, f_lim, 5000)

    # Factores de potencia según M (niveles 0, 1, ..., M-1)
    varianza = (M**2 - 1) / 12.0
    media_cuad = ((M - 1)**2) / 4.0

    # Componente continua (factor 1/4 por traslación a pasabanda)
    factor_cont = 0.25 * (varianza / r)
    psd_cont = factor_cont * (np.sinc((f - fc) / r)**2 + np.sinc((f + fc) / r)**2)

    # Posición y peso (potencia) de cada delta en -fc y +fc
    f_deltas = np.array([-fc, fc])
    peso_deltas = 0.25 * media_cuad

    return f, psd_cont, f_deltas, peso_deltas

def obtener_psd_MFSK(k, fc, r=1.0):
    """
    Calcula la PSD para un esquema de modulación M-FSK. Para esto, definimos el vector de frecuencias f de -150hz a 150hz
    y calculamos la componente continua y discreta de la PSD por separado segun la formula de la teoria.
    
    Glp = [1/(M^2 * r)] * (sum_{i=0}^{M-1} sinc((f - fi)/r))^2 + [1/(M^2)] * sum_{i=0}^{M-1} delta(f - fi)
    donde fi = (i - (M-1)/2) * r
    """

    M = 2**k

    # Frecuencias en banda base de los M tonos (separados por delta_f = r)
    indices = np.arange(M)
    f_tonos = (indices - (M - 1) / 2.0) * r

    # Mantiene 150 Hz por defecto, pero amplía el límite si k es muy grande
    f_lim = max(150.0, fc + np.max(f_tonos) + 5.0 * r)
    f = np.linspace(-f_lim, f_lim, 5000)

    # Suma de los M pulsos sinc desplazados alrededor de +fc y -fc
    suma_pos = np.zeros_like(f)
    suma_neg = np.zeros_like(f)
    for fi in f_tonos:
        suma_pos += np.sinc((f - fc - fi) / r)
        suma_neg += np.sinc((f + fc - fi) / r)

    # PSD continua en banda base evaluada en (f - fc) y (f + fc)
    glp_pos = (1.0 / (M**2 * r)) * (suma_pos**2)
    glp_neg = (1.0 / (M**2 * r)) * (suma_neg**2)

    # Factor 1/4 por traslación a pasabanda
    psd_cont = 0.25 * (glp_pos + glp_neg)

    # Posición y peso de las 2M deltas en -fc + fi y +fc + fi
    f_deltas = np.concatenate((-fc + f_tonos, fc + f_tonos))
    peso_deltas = 0.25 / (M**2)

    return f, psd_cont, f_deltas, peso_deltas

def obtener_psd_MPSK(k, fc, r=1.0):
    """
    Calcula la PSD para un esquema de modulación M-PSK. Para esto, definimos el vector de frecuencias f de -150hz a 150hz
    y calculamos la componente continua y discreta de la PSD por separado segun la formula de la teoria. En el caso de PSD
    no hay deltas discretas, por lo que solo se calcula la componente continua.

    Glp = [1/r] * sinc(f/r)^2
    """
    
    # Vector de frecuencias para la PSD
    f_lim = 150.0
    f = np.linspace(-f_lim, f_lim, 5000)

    # Componente continua (factor 1/4 por traslación a pasabanda)
    factor_cont = 0.25 * (1.0 / r)
    psd_cont = factor_cont * (np.sinc((f - fc) / r)**2 + np.sinc((f + fc) / r)**2)

    # M-PSK simétrica no tiene deltas discretas en +-fc
    f_deltas = np.array([])
    peso_deltas = 0.0

    return f, psd_cont, f_deltas, peso_deltas
