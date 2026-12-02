import tkinter as tk
from tkinter import ttk, messagebox
import simulacion

# Formatos que admiten pulso de Nyquist según el enunciado del TP (UNRZ, PNRZ y M-ario)
ADMITEN_NYQUIST = (1, 3, 7)
K_DEFECTO = 2            # Valor inicial del selector de k

def ejecutar_programa(formato, k, pulso, roll_off, incluir_TasaError):
    # Muestra un mensaje de advertencia si no se ha seleccionado un formato
    if formato == 0:
        messagebox.showwarning("Atención", "Por favor, seleccione un formato de transmisión.")
        return
    if formato != 7 and k != K_DEFECTO:
        # k solo se usa en M-ario; el resto de los formatos son binarios
        messagebox.showinfo("Atención", "El valor k solo se aplica al formato M-ario. "
                                        "Este formato se simulará como binario.")
    if pulso == 1 and formato not in ADMITEN_NYQUIST:
        messagebox.showinfo("Atención", "El pulso de Nyquist se simula para Unipolar NRZ, Polar NRZ y M-ario. "
                                        "Se usará el pulso rectangular.")
        pulso = 0
    print("Ejecutando simulación con los siguientes parámetros:")
    simulacion.simular(formato, k, pulso, roll_off / 100.0, incluir_TasaError)

def botones_ventana_principal(root, formato, k, pulso, roll_off, incluir_TasaError):
    # Botones para elegir el formato
    ttk.Label(root, text="Seleccione el formato:", font=("Arial", 12, "bold")).pack(pady=10)

    ttk.Radiobutton(root, text="1. Unipolar NRZ", variable=formato, value=1).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Radiobutton(root, text="2. Unipolar RZ", variable=formato, value=2).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Radiobutton(root, text="3. Polar NRZ", variable=formato, value=3).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Radiobutton(root, text="4. Polar RZ", variable=formato, value=4).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Radiobutton(root, text="5. Manchester", variable=formato, value=5).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Radiobutton(root, text="6. AMI", variable=formato, value=6).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Radiobutton(root, text="7. M-ario", variable=formato, value=7).pack(anchor=tk.W, padx=80, pady=2)

    # Separador 1
    ttk.Separator(root, orient='horizontal').pack(fill='x', pady=8, padx=20)

    # Selector del valor de k (solo M-ario)
    ttk.Label(root, text="Valor k para M-ario (M = 2^k):").pack()
    tk.Scale(root, from_=2, to=6, orient="horizontal", variable=k, length=220, resolution=1).pack()

    # Separador 2
    ttk.Separator(root, orient='horizontal').pack(fill='x', pady=8, padx=20)

    # Forma de pulso
    ttk.Label(root, text="Forma de pulso:", font=("Arial", 10, "bold")).pack()
    ttk.Radiobutton(root, text="Rectangular", variable=pulso, value=0).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Radiobutton(root, text="Nyquist (coseno realzado)", variable=pulso, value=1).pack(anchor=tk.W, padx=80, pady=2)
    ttk.Label(root, text="Roll-off del pulso de Nyquist [%] (0 = sinc):").pack(pady=(6, 0))
    tk.Scale(root, from_=0, to=100, orient="horizontal", variable=roll_off, length=220, resolution=5).pack()

    # Separador 3
    ttk.Separator(root, orient='horizontal').pack(fill='x', pady=8, padx=20)

    # Checkbox para incluir la Tasa de Error (Pb)
    ttk.Checkbutton(root, text="Incluir Tasa de Error (Pb)", variable=incluir_TasaError).pack(pady=5)

    # Boton para simular señal
    ttk.Button(root, text="Simular Señal", command=lambda: ejecutar_programa(formato.get(), k.get(), pulso.get(), roll_off.get(), incluir_TasaError.get())).pack(padx=6, pady=6)

def ventana_principal():
    # Creacion de la ventana con titulo, tamaño y posicion
    root = tk.Tk()
    root.title("Simulador de Transmisión en Banda Base")
    root.geometry("360x680")
    root.resizable(False, False)
    root.eval('tk::PlaceWindow . center')

    # Variables para los valores seleccionados por el usuario
    formato = tk.IntVar(value=0)
    k = tk.IntVar(value=2)
    pulso = tk.IntVar(value=0)
    roll_off = tk.IntVar(value=0)
    incluir_TasaError = tk.BooleanVar(value=False)

    # Dibujado de botones y controles en la ventana principal
    botones_ventana_principal(root, formato, k, pulso, roll_off, incluir_TasaError)

    # Asociación de la tecla Enter para ejecutar la simulación
    root.bind('<Return>', lambda event: ejecutar_programa(formato.get(), k.get(), pulso.get(), roll_off.get(), incluir_TasaError.get()))

    # Iniciar el bucle principal de la ventana
    root.mainloop()

# Llamada a la función para iniciar la ventana principal
ventana_principal()
