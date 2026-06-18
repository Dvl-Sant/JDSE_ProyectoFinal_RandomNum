"""
chi_square.py
Fase 2 - Prueba Chi-cuadrada de uniformidad, implementada desde cero.

Cadena de funciones matematicas (todo construido a mano, sin scipy):
    1) gamma(z)            : funcion Gamma via aproximacion de Stirling-Lanczos.
    2) _gser(a, x) / _gcf  : gamma incompleta regularizada (serie / fraccion continua).
    3) gammp(a, x)         : P(a, x) = gamma incompleta inferior regularizada.
    4) chi_square_cdf      : CDF de la distribucion chi-cuadrada:  F(x; k) = P(k/2, x/2).
    5) chi_square_critical : inversa de la CDF por biseccion (valor critico).
    6) chi_square_uniformity_test : aplica la prueba al dataset del LCG.

Estadistico de la prueba:
    chi2 = SUMATORIA de [ (O_i - E_i)^2 / E_i ]   con gl = k - 1
"""

import math

# --------------------------------------------------------------------------- #
# 1) Funcion Gamma (aproximacion de Stirling-Lanczos, g = 7).
# --------------------------------------------------------------------------- #
# Gamma(z) = sqrt(2*pi) * t^(z+0.5) * e^(-t) * A_g(z)
# donde t = z + g + 0.5  y  A_g(z) = c0 + SUMATORIA c_k / (z + k).
# --------------------------------------------------------------------------- #
_LANCZOS_G = 7
_LANCZOS_C = [
    0.99999999999980993,
    676.5203681218851,
    -1259.1392167224028,
    771.32342877765313,
    -176.61502916214059,
    12.507343278686905,
    -0.13857109526572012,
    9.9843695780195716e-6,
    1.5056327351493116e-7,
]


def gamma(z):
    """
    Aproxima la funcion Gamma(z). Precision ~15 digitos decimales.
    Usa reflexion para z < 0.5:  Gamma(z) = pi / (sin(pi*z) * Gamma(1-z)).
    """
    if z < 0.5:
        # Formula de reflexion (relacion de complementacion de Euler).
        return math.pi / (math.sin(math.pi * z) * gamma(1.0 - z))

    # Formula directa de Lanczos. Se desplaza z porque los coeficientes
    # estan tabulados para Gamma(z+1).
    z -= 1.0
    x = _LANCZOS_C[0]
    for i in range(1, _LANCZOS_G + 2):
        x += _LANCZOS_C[i] / (z + i)
    t = z + _LANCZOS_G + 0.5
    return math.sqrt(2.0 * math.pi) * (t ** (z + 0.5)) * math.exp(-t) * x


# --------------------------------------------------------------------------- #
# 2-3) Gamma incompleta regularizada  P(a, x) = gamma_inf(a, x) / Gamma(a).
# --------------------------------------------------------------------------- #
# Se usan dos regiones por convergencia (algoritmo de Numerical Recipes):
#   * x < a + 1  ->  expansion en serie (_gser),   devuelve P(a, x).
#   * x >= a + 1 ->  fraccion continua de Lentz (_gcf), devuelve Q(a, x) = 1 - P.
# --------------------------------------------------------------------------- #

def _gser(a, x):
    """Serie de potencias para P(a, x). Converge cuando x < a + 1."""
    if x <= 0.0:
        return 0.0
    gln = math.log(gamma(a))
    ap = a
    suma = 1.0 / a
    termino = suma
    for _ in range(1000):
        ap += 1.0
        termino *= x / ap
        suma += termino
        if abs(termino) < abs(suma) * 1e-15:
            break
    return suma * math.exp(-x + a * math.log(x) - gln)


def _gcf(a, x):
    """Fraccion continua de Lentz para Q(a, x) = 1 - P(a, x). Converge cuando x >= a + 1."""
    gln = math.log(gamma(a))
    TINY = 1e-300
    b = x + 1.0 - a
    c = 1.0 / TINY
    d = 1.0 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < TINY:
            d = TINY
        c = b + an / c
        if abs(c) < TINY:
            c = TINY
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def gammp(a, x):
    """P(a, x) = gamma incompleta inferior regularizada."""
    if x < 0.0 or a <= 0.0:
        raise ValueError("Se requiere x >= 0 y a > 0.")
    if x < a + 1.0:
        return _gser(a, x)
    return 1.0 - _gcf(a, x)


# --------------------------------------------------------------------------- #
# 4-5) Distribucion Chi-cuadrada: CDF y valor critico (inversa por biseccion).
# --------------------------------------------------------------------------- #

def chi_square_cdf(x, df):
    """
    CDF de la chi-cuadrada con 'df' grados de libertad:
        F(x; k) = P(k/2, x/2)
    """
    return gammp(df / 2.0, x / 2.0)


def chi_square_critical(alpha, df):
    """
    Valor critico chi2_{alpha, df}: el x tal que  P(X > x) = alpha,
    es decir,  F(x; df) = 1 - alpha.
    Se obtiene invirtiendo la CDF por biseccion (metodo robusto y sin derivadas).
    """
    objetivo = 1.0 - alpha
    lo, hi = 0.0, 10000.0
    for _ in range(200):                      # 200 iteraciones -> precision alta
        mid = 0.5 * (lo + hi)
        if chi_square_cdf(mid, df) < objetivo:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- #
# 6) Prueba de uniformidad Chi-cuadrada aplicada a las muestras del LCG.
# --------------------------------------------------------------------------- #
# Hipotesis nula H0: las muestras provienen de U(0, 1)  (es decir, son uniformes).
# Bajo H0, cada intervalo recibe en promedio  E_i = N / k  muestras.
# --------------------------------------------------------------------------- #

def chi_square_uniformity_test(samples, k=10, alpha=0.05):
    """
    Ejecuta la prueba Chi-cuadrada sobre una lista de muestras en [0, 1).

    Devuelve un diccionario con el estadistico, el valor critico, las
    frecuencias observadas/esperadas y el veredicto (passed).
    """
    n = len(samples)
    ancho = 1.0 / k

    # Frecuencia observada (O_i): conteo de muestras en cada uno de los k bins.
    observadas = [0] * k
    for u in samples:
        idx = min(int(u / ancho), k - 1)      # el min() cubre el caso u == 1.0
        observadas[idx] += 1

    # Frecuencia esperada (E_i) bajo uniformidad: todas iguales a N/k.
    esperada = n / k

    # Estadistico:  chi2 = SUMATORIA [ (O_i - E_i)^2 / E_i ]
    chi2 = sum((o - esperada) ** 2 / esperada for o in observadas)

    # Grados de libertad y valor critico.
    df = k - 1
    critico = chi_square_critical(alpha, df)

    # Decision: si chi2 < critico no se rechaza H0 (generador aceptado).
    aprobado = chi2 < critico

    return {
        "chi2": chi2,
        "critical": critico,
        "df": df,
        "k": k,
        "alpha": alpha,
        "observed": observadas,
        "expected": esperada,
        "passed": aprobado,
    }
