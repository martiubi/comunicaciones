# Trabajo Práctico - Fundamentos de Comunicaciones Digitales

Simulación en Python de sistemas de transmisión digital, con interfaz gráfica para elegir el esquema, ajustar sus parámetros y visualizar las señales, sus espectros y su tasa de error. El trabajo se divide en dos ejercicios:

| Ejercicio | Tema | Carpeta |
|---|---|---|
| **1** | Transmisión digital en **banda base** | [`ejercicio1/`](ejercicio1/) |
| **2** | Transmisión digital **modulada** (pasabanda) | [`ejercicio2/`](ejercicio2/) |

Cada ejercicio tiene su propio `README.md` con el detalle de su estado, su estructura y sus consideraciones.

## Contenido

### Ejercicio 1: Banda base
* **Formatos:** Unipolar NRZ, Unipolar RZ, Polar NRZ, Polar RZ, Manchester, AMI y M-ario.
* **Pulsos:** Rectangular y de Nyquist (coseno realzado con roll-off configurable; con 0 % resulta el pulso $\mathrm{sinc}(rt)$).
* **Resultados:** Forma de onda en el tiempo, PSD (teórica y estimada de la señal simulada) y curva de Pb en función de $\gamma_b$.

### Ejercicio 2: Modulación digital pasabanda
* **Modulaciones:** M-ASK, M-FSK y M-PSK (con $k = 1$ se obtienen 2ASK, 2FSK y 2PSK).
* **Resultados:** Señal modulada en el tiempo, PSD (teórica) y curva de Pb en función de $\gamma_b$ (teórica y simulada).

## Estructura del repositorio

```
.
├── README.md
├── ej1/
│   ├── README_1.md
│   ├── menu.py
│   ├── simulacion.py
│   ├── formatos.py
│   ├── PSD.py
│   ├── TasaError.py
│   └── graficar.py
└── ej2/
    ├── README_2.md
    ├── menu.py
    ├── simulacion.py
    ├── modulaciones.py
    ├── PSD.py
    ├── TasaError.py
    └── graficar.py
```

Ambos ejercicios comparten la misma organización modular:

| Archivo | Función |
|---|---|
| `menu.py` | Interfaz gráfica con Tkinter: selección del esquema y de sus parámetros. |
| `simulacion.py` | Flujo principal: genera los símbolos, la señal, la PSD y la tasa de error, y llama a los gráficos. |
| `formatos.py` / `modulaciones.py` | Generación de la señal (banda base en el ejercicio 1, modulada en el ejercicio 2). |
| `PSD.py` | Densidad espectral de potencia. |
| `TasaError.py` | Pb teórica y simulación Monte Carlo en canal AWGN. |
| `graficar.py` | Gráficos de señales, espectros y curvas de error. |

## Tecnologías utilizadas

* **Python 3**
* **Tkinter:** Interfaz gráfica.
* **NumPy:** Generación de símbolos, procesamiento de señales y simulación en canal AWGN.
* **SciPy:** Convolución por FFT, estimación de PSD (Welch) y función de error complementaria.
* **Matplotlib:** Visualización de señales, espectros y curvas de error.

## Estado del proyecto

| Nivel del enunciado | Ejercicio 1 | Ejercicio 2 |
|---|---|---|
| Nivel 1: formas de onda y PSD de al menos dos esquemas | Implementado | Implementado |
| Nivel 2: script genérico para elegir el esquema | Implementado | Implementado |
| Nivel 3a: Pb en función de $\gamma_b$ | Implementado | Implementado |
| Nivel 3b | Pendiente (efecto de la ISI) | Pendiente (control de errores) |

El enunciado pide completar el nivel 3 con **una** de las dos opciones. En ambos ejercicios se desarrolló la opción **3a**.

## Ejecución

1. Instalar las dependencias necesarias:
   ```bash
   pip install numpy scipy matplotlib
   ```
   Tkinter viene incluido con Python en la mayoría de las instalaciones.

2. Ejecutar el menú del ejercicio deseado desde su carpeta:
   ```bash
   cd ejercicio1
   python menu.py
   ```
   ```bash
   cd ejercicio2
   python menu.py
   ```

3. Elegir el esquema, ajustar los parámetros y presionar **Simular Señal** (o la tecla Enter).

## Bibliografía

* *Comunicaciones Digitales*, apunte de la cátedra (2023).