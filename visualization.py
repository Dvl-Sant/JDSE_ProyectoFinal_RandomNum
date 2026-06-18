"""
visualization.py
Fase 3 - Visualizacion del histograma de las muestras generadas por el LCG.

Objetivo del grafico: evidenciar si la distribucion de frecuencias es plana
(uniforme, generador impredecible) o si presenta sesgos predecibles.
matplotlib es una biblioteca de graficacion, NO de generacion aleatoria, por
lo que su uso es totalmente compatible con las restricciones del proyecto.
"""

import matplotlib.pyplot as plt


def plot_histogram(samples, k, observed, expected, chi2, critical, passed):
    """
    Dibuja el histograma de frecuencias observadas con la linea de la
    frecuencia esperada superpuesta, y anota el veredicto de la prueba.
    """
    fig, ax = plt.subplots(figsize=(10, 6))

    # Bordes y centros de los k intervalos en [0, 1).
    bordes = [i / k for i in range(k + 1)]
    centros = [(bordes[i] + bordes[i + 1]) / 2 for i in range(k)]

    # Barras: frecuencia observada por intervalo.
    ax.bar(centros, observed, width=1.0 / k, color="#4C72B0",
           edgecolor="white", label="Frecuencia observada (O)")

    # Linea de referencia: frecuencia esperada bajo uniformidad.
    ax.axhline(expected, color="#C44E52", linewidth=2, linestyle="--",
               label=f"Frecuencia esperada (E = {expected:.1f})")

    # Titulo con el resumen del veredicto.
    estado = "APROBADO (uniforme)" if passed else "REPROBADO (sesgado)"
    ax.set_title(f"Test Chi-Cuadrada del LCG  |  {estado}\n"
                 f"chi2 = {chi2:.3f}   |   critico = {critical:.3f}   |   k = {k}",
                 fontsize=12)
    ax.set_xlabel("Intervalo normalizado [0, 1)")
    ax.set_ylabel("Frecuencia")
    ax.set_xlim(0, 1)
    ax.legend(loc="lower right")
    ax.grid(axis="y", linestyle=":", alpha=0.4)

    plt.tight_layout()
    plt.show()
