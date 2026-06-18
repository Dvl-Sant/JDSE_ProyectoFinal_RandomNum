"""
lcg.py
Fase 1 - Generador Congruencial Lineal (LCG).

Ecuacion del generador:
    X_(n+1) = (a * X_n + c) mod m

Parametros elegidos (estandar glibc / ANSI C):
    m = 2^31          (modulo)
    a = 1103515245    (multiplicador)
    c = 12345         (incremento)

Justificacion via Teorema de Hull-Dobell (periodo completo = m):
    1) c y m deben ser coprimos: 12345 es impar y m es potencia de 2  -> gcd = 1.
    2) (a - 1) divisible por todo factor primo de m: el unico factor primo
       de 2^31 es 2, y (a - 1) = 1103515244 es par.
    3) Si 4 divide a m, 4 debe dividir a (a - 1): 1103515244 / 4 = 275878811.
Las tres condiciones se cumplen, por tanto el periodo es exactamente m = 2^31.
"""


class LCG:
    # Constantes del generador (estandar glibc / ANSI C).
    MODULUS = 1 << 31            # m = 2^31 = 2147483648
    MULTIPLIER = 1103515245      # a
    INCREMENT = 12345            # c

    def __init__(self, seed):
        """
        Inicializa el generador con una semilla entera.

        La semilla determina por completo la secuencia (determinismo del LCG):
        conocida X0, todos los X_n siguientes quedan fijados.
        """
        if not isinstance(seed, int):
            raise TypeError("La semilla debe ser un entero.")
        self.state = seed % self.MODULUS

    def next_int(self):
        """
        Aplica un paso de la recurrencia y devuelve el entero X_(n+1) en [0, m).

            X_(n+1) = (a * X_n + c) mod m

        El operador 'mod m' es el que mantiene la secuencia acotada en [0, m):
        es el resto de la division, por lo que nunca puede alcanzar m.
        """
        self.state = (self.MULTIPLIER * self.state + self.INCREMENT) % self.MODULUS
        return self.state

    def next(self):
        """
        Devuelve un numero pseudo-aleatorio en [0, 1).

        Normaliza el entero dividiendolo por el modulo:
            u = X / m
        Este mapeo lineal [0, m) -> [0, 1) es requisito para poder aplicar
        pruebas estadisticas continuas (como la Chi-cuadrada).
        """
        return self.next_int() / self.MODULUS

    def sample(self, n):
        """Genera una lista de n muestras en [0, 1)."""
        return [self.next() for _ in range(n)]
