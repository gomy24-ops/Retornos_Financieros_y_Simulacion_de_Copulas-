# Retornos_Financieros_y_Simulacion_de_Copulas-
# Modelación de dependencia entre XOM y CVX con cópulas

Modelación conjunta de los rendimientos diarios de Exxon Mobil (XOM) y Chevron (CVX). Se separan las distribuciones marginales de la estructura de dependencia (teorema de Sklar), se comparan cuatro cópulas (gaussiana, t, Clayton y Gumbel) y se simulan trayectorias de precios con las cópulas gaussiana y t. Todo el análisis está en R.

## Datos

- Dos archivos csv con precios históricos diarios (columnas `Fecha` y `Cierre`, fechas en formato `dd.mm.aaaa`).
- CVX incluye una fila extra (25.12.2025, mercado cerrado). Las series se alinean por fecha con `merge`.
- Retornos: log-retornos diarios, `r_t = ln(P_t / P_{t-1})`, en decimales (251 observaciones).

## Metodología

1. **Retornos y alineación de fechas.** Lectura de los csv, `merge` por fecha y `diff(log(Cierre))`.
2. **Marginales.** Ajuste por máxima verosimilitud de la normal y la t de Student (`fitdistrplus`, `fGarch`), comparadas con AIC y BIC.
3. **Pruebas de normalidad.** Shapiro–Wilk, Jarque–Bera, Anderson–Darling y Lilliefors, más QQ-plots e histogramas.
4. **Bondad de ajuste de la t.** Anderson–Darling, Cramér–von Mises y Kolmogorov–Smirnov sobre `F(r)` contra la uniforme (`goftest`).
5. **Cópulas (IFM).** Pseudo-observaciones `U = F(r; θ̂)` y ajuste por máxima verosimilitud de las cuatro familias (`copula`).
6. **Selección.** AIC, BIC, razón de verosimilitud entre t y gaussiana, coeficientes de cola teóricos y empíricos, y `gofCopula` (estadístico Sn, bootstrap paramétrico).
7. **Simulación.** Algoritmos de las cópulas gaussiana y t implementados a mano, transformación a retornos con las inversas de las marginales y construcción de trayectorias de precios.
8. **Opcional.** VaR y CVaR de un portafolio de dos activos por Monte Carlo.

## Resultados

**Marginales**
- La normalidad se rechaza en ambas series (asimetría negativa y colas algo más pesadas que la normal).
- La t no se rechaza como marginal en ninguna serie (p entre 0.76 y 0.98 en AD, CvM y KS). Se usa en ambas.
- No hay autocorrelación en los retornos ni evidencia sólida de agrupamiento de volatilidad, por lo que no se aplica filtrado GARCH.

**Dependencia y cópulas**
- Dependencia fuerte: Pearson ≈ 0.87 y tau de Kendall ≈ 0.66.

| Cópula | logLik | AIC | BIC | p-valor gofCopula |
|---|---|---|---|---|
| t | 176.80 | −349.59 | −342.54 | 0.693 |
| Gaussiana | 173.65 | −345.31 | −341.78 | 0.634 |
| Gumbel | 157.70 | −313.40 | −309.87 | 0.0025 |
| Clayton | 147.41 | −292.81 | −289.29 | 0.0025 |

- Se rechazan Clayton y Gumbel; no se rechazan la t ni la gaussiana.
- La t tiene el menor AIC y BIC. Frente a la gaussiana, la razón de verosimilitud da p ≈ 0.012.
- Dependencia de cola de la t ajustada: λ_L = λ_U ≈ 0.46. Los coeficientes empíricos (q = 0.05 y 0.10) son más altos y parecidos en ambas colas, pero con n = 251 son muy ruidosos.
- Se elige la **cópula t**; la gaussiana se mantiene como referencia en la simulación.

**Pendiente:** resultados de la simulación (verificación de tau y λ simulados, trayectorias de precios) y, opcionalmente, VaR y CVaR.

## Notas

- `gofCopula` con la t exige grados de libertad enteros, por lo que se redondea ν en esa prueba. En la simulación se usa ν sin redondear.
- La cópula t usa un único `W ~ χ²_ν` por par (U, V); eso genera la dependencia de cola.
- Al llamar `ad.test` y `cvm.test`, usar el prefijo `goftest::` o `nortest::`, porque ambos paquetes comparten nombres de función.

## Referencias

- McNeil, Frey y Embrechts (2015). *Quantitative Risk Management*. Princeton University Press.
- Joe (2014). *Dependence Modeling with Copulas*. Chapman & Hall/CRC.
- Nelsen (2006). *An Introduction to Copulas*. Springer.
