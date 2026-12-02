import numpy as np

def senal_MASK(senal_base, t, fc):
    """
    M-ASK no tiene componente de cuadrtura, por lo que la señal modulada es simplemente la señal base
    multiplicada por la portadora. La portadora es una señal sinusoidal de frecuencia fc.
    """

    portadora = np.sin(2 * np.pi * fc * t)

    # Modulación M-ASK
    senal_modulada = senal_base * portadora

    return senal_modulada

def senal_MFSK(senal_base, t, k, fc):
    """
    M-FSK no se separa en componentes de I y Q, sino que se mapean los simbolos a frecuencias distintas.
    La frecuencia de la señal modulada es Fc +- simbolo*fd, donde fd es una desviacion de frecuencia que decide el diseño del sistema.
    
    En este caso, se decidio fd = fc/(2**k - 1) para que el cambio de frecuencia sea vicible pero que no haya frecuencias negativas.

    La fase de la señal no debe cambiar abruptamente en M-FSK estandar, por lo que a nivel logico lo que se hace es acumular
    la fase de la señal para saber con que fase debe empezar cada simbolo. Luego se le suma la fase junto con su deviacion en frecuencia
    como un desfase a la portadora.
    """

    delta_f = fc / (2**k - 1)
    desviacion_frec = (senal_base - (2**k - 1) / 2) * delta_f
    
    # Modulación M-FSK (Fase Continua)
    desfase = 2 * np.pi * np.cumsum(desviacion_frec) / (20 * fc)
    senal_modulada = np.sin(2 * np.pi * fc * t + desfase)

    return senal_modulada

def senal_MPSK(senal_base, t, k, fc):
    """
    M-PSK no tiene componentes de disteinta amplitud, por lo que la señal modulada es simplemente la
    señal portadora con la fase correspondiente a cada símbolo. La fase estandard se calcula como (2 * pi * simbolo) / M.

    Es mas facil de entender a nivel logico M-PSK en este formato que descomponiendola en sus componentes de I y Q,
    ya que así solo necesitamos un solo vector de simbolos en lugar de dos.
    """
    
    senal_base_fase = (2 * np.pi * senal_base) / (2**k)
    
    # Modulación M-PSK
    senal_modulada = np.sin(2 * np.pi * fc * t + senal_base_fase)

    return senal_modulada
