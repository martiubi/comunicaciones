## Ejercicio 1
 
Aplicación en Python con interfaz gráfica para simular y visualizar esquemas de transmisión digital en **banda base**: formas de onda en el tiempo, densidad espectral de potencia (PSD) y tasa de error de bit (Pb).
 
## Tecnologías utilizadas
 
* **Python 3**
* **Tkinter:** Interfaz gráfica y controles de configuración.
* **NumPy:** Generación de símbolos, conformación de pulsos y simulación en canal AWGN.
* **SciPy:** Convolución por FFT, estimación de la PSD (método de Welch) y función de error complementaria.
* **Matplotlib:** Visualización de señales en el tiempo, espectros y curvas de error.
## Formatos y pulsos disponibles
 
| Formato | Amplitudes $a_k$ | Pulso |
|---|---|---|
| Unipolar NRZ | $0,\ A$ | Rectangular o Nyquist |
| Unipolar RZ | $0,\ A$ | Rectangular ($\tau = D/2$) |
| Polar NRZ | $\pm A/2$ | Rectangular o Nyquist |
| Polar RZ | $\pm A/2$ | Rectangular ($\tau = D/2$) |
| Manchester | $\pm A/2$ | Rectangular dividido (+/−) |
| AMI | $0$; unos alternados $\pm A/2$ | Rectangular |
| M-ario ($M = 2^k$) | $\pm A/2,\ \pm 3A/2,\ \dots,\ \pm (M-1)A/2$ | Rectangular o Nyquist |
 
El pulso de Nyquist es un coseno realzado con roll-off configurable de 0 a 100 % (con 0 % resulta el pulso $\mathrm{sinc}(rt)$).
 
## Estructura del proyecto
 
| Archivo | Función |
|---|---|
| `menu.py` | Interfaz gráfica: selección de formato, valor de $k$, forma de pulso, roll-off y opción de incluir la Pb. |
| `simulacion.py` | Flujo principal: genera los símbolos, la señal, la PSD y la Pb, y llama a los gráficos. |
| `formatos.py` | Generación de la forma de onda de cada formato y de los pulsos (rectangular, Manchester y Nyquist). |
| `PSD.py` | PSD teórica (ec. 1.39 del apunte, con deltas para los formatos unipolares) y estimación de Welch sobre la señal simulada. |
| `TasaError.py` | Pb teórica en función de $\gamma_b = E_b/\eta$ y simulación Monte Carlo. |
| `graficar.py` | Gráficos de símbolos, señal en banda base, PSD y curva de Pb. |
 
## Estado del proyecto
 
### Implementado
* **Menú principal (`menu.py`):** Selección del formato, orden $M = 2^k$ (solo M-ario), forma de pulso, roll-off y opción de incluir la tasa de error. Muestra avisos cuando una opción no se aplica al formato elegido.
* **Formas de onda:** Los siete formatos, con pulso rectangular o de Nyquist. En Nyquist se marcan los instantes de muestreo, donde la interferencia entre símbolos es nula.
* **Densidad Espectral de Potencia (PSD):** Cálculo teórico para cada formato, con las componentes discretas (deltas) de los formatos unipolares marcadas en su posición, y contraste con la PSD estimada de la señal simulada.
* **Tasa de Error de Bit (Pb):** Curva teórica y simulación Monte Carlo en función de $\gamma_b$ para todos los formatos, con detección óptima y código Gray en M-ario.
### Pendiente
* **Interferencia intersimbólica (ISI):** Mostrar por simulación el efecto de la ISI (opción 3b del enunciado). El proyecto cubre la opción 3a (Pb en función de $\gamma_b$).
## Consideraciones
 
* La velocidad binaria es $r_b = 1\ \text{bit/s}$, por lo que el eje de frecuencias en Hz equivale a $f/r_b$.
* La PSD se muestra en escala lineal. Las deltas se dibujan como flechas de igual altura: indican la frecuencia donde están, no su peso.
* La Pb con pulso de Nyquist supone filtro adaptado e interferencia intersimbólica nula, por lo que no depende del roll-off.
* La simulación de Pb se realiza sobre la variable de decisión (salida del filtro adaptado) con ruido gaussiano blanco, no sobre la forma de onda completa.
* Las expresiones de Pb de AMI y Manchester y la PSD de AMI no figuran explícitas en el apunte. Se dedujeron con el mismo método (ec. 1.32 y 1.33, y sec. 2).
## Ejecución
 
1. Instalar las dependencias necesarias:
```bash
pip install numpy scipy matplotlib
```
   Tkinter viene incluido con Python en la mayoría de las instalaciones.
 
2. Ubicarse en la carpeta del ejercicio y ejecutar el menú:
```bash
cd ejercicio1
python menu.py
```
 
3. Elegir un formato, ajustar los parámetros y presionar **Simular Señal** (o la tecla Enter).
 

