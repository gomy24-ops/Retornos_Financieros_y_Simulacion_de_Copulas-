
library(fitdistrplus)
library(fGarch)
library(copula)
library(goftest)
library(nortest)   
library(tseries) 

# Función para leer los datos y convertir la fecha a formato Date
leer <- function(f) {
  d <- read.csv(f, fileEncoding = "UTF-8-BOM")
  d$Fecha <- as.Date(d$Fecha, format = "%d.%m.%Y")
  d[order(d$Fecha), c("Fecha", "Cierre")]
}

# Datos históricos de Exxon Mobil Corporation
xom <- leer("C:\\Users\\gomy2\\Downloads\\Datos históricos XOM (1).csv")
# Datos históricos de Chevron Corporation
cvx <- leer("C:\\Users\\gomy2\\Downloads\\Datos históricos CVX.csv")


# CVX tiene una fila extra: 25.12.2025 (Navidad, mercado cerrado).
# Alinear por fecha (quita el 25.12.2025 de CVX)
P <- merge(xom, cvx, by = "Fecha", suffixes = c("_XOM", "_CVX"))
r1 <- diff(log(P$Cierre_XOM))
r2 <- diff(log(P$Cierre_CVX))
length(r1)  

# Ajustar marginales por Maxima Verosimlitud (MLE)
ajusta <- function(r) {
  fn <- fitdist(r, "norm")
  ft <- fitdist(r, "std", start = list(mean = mean(r), sd = sd(r), nu = 5))
  print(data.frame(modelo = c("normal", "t"),
                   AIC = c(fn$aic, ft$aic), BIC = c(fn$bic, ft$bic)))
  ft
}
ft_XOM <- ajusta(r1)
ft_CVX <- ajusta(r2)

# Observación de los parámetros estimados
tabla <- rbind(XOM = ft_XOM$estimate, CVX = ft_CVX$estimate)
round(tabla, 5)


# Pruebas normalidad
  
pruebas <- function(r) {
  c(Shapiro_Wilk     = shapiro.test(r)$p.value,
    Jarque_Bera      = jarque.bera.test(r)$p.value,
    Anderson_Darling = ad.test(r)$p.value,
    Lilliefors_KS    = lillie.test(r)$p.value)
}
round(rbind(XOM = pruebas(r1), CVX = pruebas(r2)), 4)

# Gráficos
par(mfrow = c(2, 2))
qqnorm(r1, main = "QQ-plot XOM"); qqline(r1)
qqnorm(r2, main = "QQ-plot CVX"); qqline(r2)
hist(r1, breaks = 30, freq = FALSE, main = "XOM"); curve(dnorm(x, mean(r1), sd(r1)), add = TRUE)
hist(r2, breaks = 30, freq = FALSE, main = "CVX"); curve(dnorm(x, mean(r2), sd(r2)), add = TRUE)

# Pruebasd de bondad de ajuste para la t de Student
pruebas_t <- function(r, ft) {
  p <- pstd(r, mean = ft$estimate["mean"], sd = ft$estimate["sd"],
            nu = ft$estimate["nu"])
  c(Anderson_Darling = goftest::ad.test(p, "punif")$p.value,
    Cramer_von_Mises = goftest::cvm.test(p, "punif")$p.value,
    KS               = ks.test(p, "punif")$p.value)
}
# Resultados de las pruebas de bondad de ajuste para la t de Student
pruebas_t(r1, ft_XOM)
pruebas_t(r2, ft_CVX)

# Pseudo-observaciones para la t de Student

# Uniformes con las marginales t ajustadas 
u_XOM <- pstd(r1, mean = ft_XOM$estimate["mean"], sd = ft_XOM$estimate["sd"], nu = ft_XOM$estimate["nu"])
u_CVX <- pstd(r2, mean = ft_CVX$estimate["mean"], sd = ft_CVX$estimate["sd"], nu = ft_CVX$estimate["nu"])
U  <- cbind(u_XOM, u_CVX)

# Alternativa CML , solo con rangos
Ucml <- pobs(cbind(r1, r2))
x11()
plot(U, main = "Escala uniforme", xlab = "XOM", ylab = "CVX")
cor(r1, r2, method = "kendall")      # tau empírica
cor(r1, r2, method = "spearman")

# Ajuste de copulas
f_gauss   <- fitCopula(normalCopula(dim = 2), U, method = "ml")
f_t       <- fitCopula(tCopula(dim = 2, df.fixed = FALSE), U, method = "ml")
f_clayton <- fitCopula(claytonCopula(dim = 2), U, method = "ml")
f_gumbel  <- fitCopula(gumbelCopula(dim = 2), U, method = "ml")

# Comparación de modelos
k   <- c(1, 2, 1, 1)
ll  <- sapply(list(f_gauss, f_t, f_clayton, f_gumbel), logLik)
tab <- data.frame(copula = c("Gaussiana", "t", "Clayton", "Gumbel"),
                  logLik = ll, AIC = -2*ll + 2*k, BIC = -2*ll + k*log(nrow(U)))
tab

# Cálculo de lambda_L y lambda_U
lambda(f_t@copula)          # lower y upper de la t ajustada
lambda(f_clayton@copula)    # solo cola inferior
lambda(f_gumbel@copula)     # solo cola superior


Cn <- function(q) mean(U[,1] <= q & U[,2] <= q)
q  <- c(0.05, 0.10)
Cn(q[1]) / q[1]; Cn(q[2]) / q[2]                              # lambda_L empírico
(1 - 2*c(0.95, 0.90) + sapply(c(0.95, 0.90), Cn)) / (1 - c(0.95, 0.90))  # lambda_U

# Pruebas de bondad de ajuste para las copulas
set.seed(123)
gofCopula(normalCopula(coef(f_gauss)), U, N = 200, method = "Sn")
# redondeando los grados de libertad a un entero
gofCopula(
  copula = tCopula(
    param = coef(f_t)[1],
    df = as.integer(round(coef(f_t)[2])),
    df.fixed = TRUE
  ),
  x = U,
  N = 1000
)
gofCopula(claytonCopula(coef(f_clayton)), U, N = 200, method = "Sn")
gofCopula(gumbelCopula(coef(f_gumbel)), U, N = 200, method = "Sn")
