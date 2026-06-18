# Generador de Numeros Pseudo-Aleatorios (LCG) + Test Chi-Cuadrada

Proyecto academico que implementa desde cero un Generador Congruencial Lineal
(LCG) y evalua su nivel de imprevisibilidad mediante la prueba estadistica
Chi-cuadrada, construida tambien a mano (incluyendo la funcion Gamma).

## Objetivo

Construir un motor de generacion de numeros pseudo-aleatorios usando logica
matematica pura (sin bibliotecas de numeros aleatorios) y medir
estadisticamente su uniformidad / imprevisibilidad.

## Restricciones cumplidas

- No se usa `random`, `numpy.random`, `secrets` ni ninguna biblioteca de
  generacion aleatoria.
- Todo el motor se basa en la recurrencia matematica del LCG.
- La prueba Chi-cuadrada y la funcion Gamma se implementan a mano (sin
  `scipy`): el valor critico se obtiene invirtiendo la CDF por biseccion.

## Estructura de archivos

```
prng_project/
|-- lcg.py            Fase 1: generador LCG (X_(n+1) = (a*X_n + c) mod m)
|-- chi_square.py     Fase 2: test Chi-cuadrada + funcion Gamma desde cero
|-- visualization.py  Fase 3: histograma con matplotlib
|-- main.py           Orquestador: encadena las tres fases
|-- requirements.txt  Dependencias (matplotlib)
`-- README.md         Este documento
```

## Flujo de ejecucion

```
                 main.py
                    |
                    v
        +-----------------------+
        |  Fase 1: lcg.LCG      |
        |  Genera N muestras    |
        |  en [0, 1)            |
        +-----------------------+
                    |
                    v
        +-----------------------+
        |  Fase 2: chi_square   |
        |  Agrupa en k bins     |
        |  Calcula chi2         |
        |  Calcula valor crit   |
        |  Veredicto            |
        +-----------------------+
                    |
                    v
        +-----------------------+
        |  Fase 3: visualization|
        |  Histograma + linea E |
        |  Muestra el grafico   |
        +-----------------------+
```

## Parametros del LCG (estandar glibc / ANSI C)

| Parametro  | Simbolo | Valor       | Razon                             |
|------------|---------|-------------|-----------------------------------|
| Modulo     | m       | 2^31        | Periodo maximo = m                |
| Multipl.   | a       | 1103515245  | Cumple Hull-Dobell (reglas 2 y 3) |
| Incremento | c       | 12345       | Coprimo con m (regla 1 de H-D)    |

Estos valores cumplen el Teorema de Hull-Dobell, garantizando un periodo
completo igual a m = 2^31 (la secuencia recorre todos los valores posibles
antes de repetirse).

## Resultados esperados

Con N = 10000 muestras y k = 10 intervalos:

| Magnitud                  | Valor   |
|---------------------------|---------|
| Frecuencia esperada (E)   | 1000    |
| Valor critico chi2_0.05,9 | 16.919  |
| Estadistico chi2 (tipico) | ~6      |

Veredicto: chi2 < 16.919  =>  **APROBADO** (generador suficientemente uniforme).

## Como ejecutar

```bash
pip install -r requirements.txt
python main.py
```

La salida por consola muestra el estadistico chi2, el valor critico y el
veredicto (APROBADO / REPROBADO), y se abre una ventana con el histograma.
