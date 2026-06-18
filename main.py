"""
main.py
Orquestador del proyecto. Ejecuta secuencialmente las tres fases:
    Fase 1 - Genera el dataset con el LCG.
    Fase 2 - Aplica la prueba Chi-cuadrada.
    Fase 3 - Muestra el histograma con el veredicto.
"""

from lcg import LCG
from chi_square import chi_square_uniformity_test
from visualization import plot_histogram


def main():
    # Parametros del experimento.
    N = 10000          # tamano del dataset (>= 10 000 segun enunciado)
    K = 10             # numero de intervalos (configurable)
    ALPHA = 0.05       # nivel de significancia
    SEED = 42          # semilla del LCG

    print("=" * 64)
    print("  GENERADOR PSEUDO-ALEATORIO (LCG)  +  TEST CHI-CUADRADA")
    print("=" * 64)

    # ------------------------------------------------------------------ #
    # Fase 1: generacion del dataset.
    # ------------------------------------------------------------------ #
    generador = LCG(seed=SEED)
    print("\n[Fase 1] Generador LCG (estandar glibc / ANSI C)")
    print(f"  m (modulo)      = {LCG.MODULUS}   (2^31)")
    print(f"  a (multiplicad) = {LCG.MULTIPLIER}")
    print(f"  c (incremento)  = {LCG.INCREMENT}")
    print(f"  semilla X0      = {SEED}")

    muestras = generador.sample(N)
    print(f"\n  Muestras generadas: {N} en [0, 1).")
    print(f"  Primeras 5: {[round(s, 5) for s in muestras[:5]]}")

    # ------------------------------------------------------------------ #
    # Fase 2: prueba Chi-cuadrada.
    # ------------------------------------------------------------------ #
    print(f"\n[Fase 2] Test Chi-Cuadrada  (k = {K}, alpha = {ALPHA})")
    resultado = chi_square_uniformity_test(muestras, k=K, alpha=ALPHA)

    print(f"  Frecuencia esperada  E      = {resultado['expected']:.1f}")
    print(f"  Frecuencias observadas O    = {resultado['observed']}")
    print(f"  Estadistico chi2            = {resultado['chi2']:.4f}")
    print(f"  Grados de libertad (gl)     = {resultado['df']}")
    print(f"  Valor critico chi2_0.05,gl  = {resultado['critical']:.4f}")

    if resultado["passed"]:
        print("\n  >> RESULTADO: APROBADO.")
        print("     No se rechaza H0: el generador es suficientemente uniforme.")
    else:
        print("\n  >> RESULTADO: REPROBADO.")
        print("     Se rechaza H0: el generador presenta sesgo predecible.")

    # ------------------------------------------------------------------ #
    # Fase 3: visualizacion.
    # ------------------------------------------------------------------ #
    print("\n[Fase 3] Mostrando histograma...")
    plot_histogram(
        muestras,
        resultado["k"],
        resultado["observed"],
        resultado["expected"],
        resultado["chi2"],
        resultado["critical"],
        resultado["passed"],
    )


if __name__ == "__main__":
    main()
