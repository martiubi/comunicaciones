import tkinter as tk
from tkinter import ttk, messagebox
import simulacion as simulacion

def ejecutar_programa(modulacion, k, fc, incluir_TasaError, con_fec):
    # Muestra un mensaje de advertencia si no se ha seleccionado una modulación
    if modulacion == 0:
        messagebox.showwarning("Atención", "Por favor, seleccione un tipo de modulación.")
    else:
        print("Ejecutando simulación con los siguientes parámetros:")
        print(f"Modulación: {modulacion}, k: {k}, fc: {fc}, Incluir Tasa de Error: {incluir_TasaError}, Con FEC: {con_fec}")
        simulacion.simular(modulacion, k, fc, incluir_TasaError, con_fec)

def botones_ventana_principal(root, modulacion, k, fc, incluir_TasaError, con_fec):
    # Botones para elegir la modulacion
    ttk.Label(root, text="Seleccione la modulación:", font=("Arial", 12, "bold")).pack(pady=10)

    ttk.Radiobutton(root, text="1. M-ASK", variable=modulacion, value=1).pack(anchor=tk.W, padx=80, pady=4)
    ttk.Radiobutton(root, text="2. M-FSK", variable=modulacion, value=2).pack(anchor=tk.W, padx=80, pady=4)
    ttk.Radiobutton(root, text="3. M-PSK", variable=modulacion, value=3).pack(anchor=tk.W, padx=80, pady=4)

    # Separador 1
    ttk.Separator(root, orient='horizontal').pack(fill='x', pady=10, padx=20)

    # Selector del valor de k
    ttk.Label(root, text="Seleccione el valor k (M = 2^k):").pack()
    tk.Scale(root, from_=1, to=10, orient="horizontal", variable=k, length=220, resolution=1).pack()

    # Selector de la frecuencia portadora (fc)
    ttk.Label(root, text="Frecuencia portadora (fc) [Hz]:").pack(pady=(10, 0))
    def ajustar_fc(val):
        v = int(float(val))
        if v <= 2:
            fc.set(1)
        else:
            fc.set(round(v / 5) * 5)
    tk.Scale(root, from_=1, to=100, orient="horizontal", variable=fc, length=220, resolution=1, command=ajustar_fc).pack()

    # Separador 2
    ttk.Separator(root, orient='horizontal').pack(fill='x', pady=10, padx=20)

    # Checkbox para incluir la Tasa de Error (Pb)
    frame_checks = ttk.Frame(root)
    frame_checks.pack(pady=5)

    ttk.Checkbutton(frame_checks, text="Incluir Tasa de Error (Pb)", variable=incluir_TasaError).pack(side="left", padx=6)

    ttk.Checkbutton(frame_checks, text="Código de Corrección de Errores", variable=con_fec).pack(side="left", padx=6)

    # Boton para simular señal
    ttk.Button(root, text="Simular Señal", command=lambda: ejecutar_programa(modulacion.get(), k.get(), fc.get(), incluir_TasaError.get(), con_fec.get())).pack(padx=6, pady=6)

def ventana_principal():
    # Creacion de la ventana con titulo, tamaño y posicion
    root = tk.Tk()
    root.title("Simulador de Transmisión Digital")
    root.geometry("360x480")
    root.resizable(False, False)
    root.eval('tk::PlaceWindow . center')

    # Variables para los valores seleccionados por el usuario
    modulacion = tk.IntVar(value=0)
    k = tk.IntVar(value=1)
    fc = tk.IntVar(value=1)
    incluir_TasaError = tk.BooleanVar(value=False)
    con_fec = tk.BooleanVar(value=False)

    # Dibujado de botones y controles en la ventana principal
    botones_ventana_principal(root, modulacion, k, fc, incluir_TasaError, con_fec)

    # Asociación de la tecla Enter para ejecutar la simulación
    root.bind('<Return>', lambda event: ejecutar_programa(modulacion.get(), k.get(), fc.get(), incluir_TasaError.get(), con_fec.get()))

    # Iniciar el bucle principal de la ventana
    root.mainloop()

# Llamada a la función para iniciar la ventana principal
ventana_principal()

#Commit final