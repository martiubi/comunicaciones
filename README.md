# Simulador de Comunicaciones Digitales

Aplicación en Python con interfaz gráfica para simular y visualizar esquemas de modulación digital pasabanda (**M-ASK**, **M-PSK** y **M-FSK**).

## Tecnologías utilizadas

* **Python 3**
* **Tkinter:** Interfaz gráfica y controles de configuración.
* **NumPy:** Generación de símbolos, procesamiento de señales y simulación en canal AWGN.
* **Matplotlib:** Visualización de señales en el tiempo, espectros y curvas de error.

## Estado del proyecto

### Implementado
* **Menú principal (`menu.py`):** Selección del tipo de modulación, orden de modulación ($M = 2^k$) y frecuencia de portadora ($f_c$).
* **Motor de simulación:** Flujo de ejecución y generación de la señal banda base a partir de secuencias de símbolos.
* **Modulación y graficado:** Cálculo y visualización en el dominio del tiempo de las señales moduladas **M-ASK**, **M-PSK** y **M-FSK**.

### Pendiente
* **Densidad Espectral de Potencia (PSD):** Funciones desarrolladas, pendientes de integrar en la ventana de resultados.
* **Tasa de Error de Bit (BER):** Cálculo teórico y simulación Monte Carlo desarrollados, pendientes de integrar en el flujo principal.
* **Codificación de canal:** Implementar un código de corrección de errores (FEC) y evaluar su impacto en la tasa de error.

## Ejecución

1. Instalar las dependencias necesarias:
   ```bash
   pip install numpy matplotlib