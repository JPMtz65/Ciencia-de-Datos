pacman::p_load(tidyverse, lubridate, tseries, forecast, timeSeries,
               lmtest, nortest, ggplot2, gridExtra, broom)

set.seed(1989) #Taylor's Version

#Cargamos los datos
data("AirPassengers")


#Funcion para analizar la serie
ts_analyze <- function(ts, type = "multiplicative", lag_max = NULL){
  #Descomponemos la serie en tendencia, ciclos y comp aleatoria
  descomposicion <- stats::decompose(ts, type = type)
  
  descomp_df <- data.frame(
    tiempo = getTime(descomposicion$x),
    serie = descomposicion$x,
    tendencia = descomposicion$trend,
    ciclos = descomposicion$seasonal,
    aleatoria = descomposicion$random)
  
  #Guardamos los plots
  gg_serie <- ggplot(data = descomp_df, aes(x = tiempo, y = serie)) +
    geom_line(col = "#67817e", linewidth = 1) + xlab(NULL) + ylab(NULL) +
    theme_minimal() + ggtitle("Serie")
  
  gg_tendencia <- ggplot(data = descomp_df, aes(x = tiempo, y = tendencia)) +
    geom_line(col = "#816777", linewidth = 1) + xlab(NULL) + ylab(NULL) +
    theme_minimal() + ggtitle("Tendencia")
  
  gg_ciclos <- ggplot(data = descomp_df, aes(x = tiempo, y = ciclos)) +
    geom_line(col = "#816777", linewidth = 1) + xlab(NULL) + ylab(NULL) +
    theme_minimal() + ggtitle("Ciclos")
  
  gg_aleatoria <- ggplot(data = descomp_df, aes(x = tiempo, y = aleatoria)) +
    geom_line(col = "#67817e", linewidth = 1) + xlab(NULL) + ylab(NULL) +
    theme_minimal() + ggtitle("Componente aleatoria") +
    geom_hline(yintercept = 0, col = "#817e67", linewidth = 1, linetype = "dashed")
  
  print(
    grid.arrange(gg_serie, gg_tendencia, gg_ciclos, gg_aleatoria, ncol = 2))
  
  #Hacemos el ACF y el PACF
  confianza <- 1.96 / sqrt(length(ts))
  
  #ACF
  acf_ts <- acf(ts, plot = FALSE, lag.max = lag_max)
  acf_df <- data.frame(lag = acf_ts$lag, acf = acf_ts$acf)
  
  gg_acf <- ggplot(acf_df, aes(x = lag, y = acf)) + geom_bar(stat = "identity", fill = "#67817e") +
    geom_hline(yintercept = c(-confianza, confianza), linetype = "dashed", color = "#817e67",
               linewidth = 1) +
    labs(title = "ACF", x = "Lag", y = NULL) + theme_minimal() +
    geom_hline(yintercept = 0, col = "black")
  
  #PACF
  pacf_ts <- pacf(ts, plot = FALSE, lag.max = lag_max)
  pacf_df <- data.frame(lag = pacf_ts$lag, pacf = pacf_ts$acf)
  
  gg_pacf <- ggplot(pacf_df, aes(x = lag, y = pacf)) + geom_bar(stat = "identity", fill = "#816777") +
    geom_hline(yintercept = c(-confianza, confianza), linetype = "dashed", color = "#817e67",
               linewidth = 1) +
    labs(title = "PACF", x = "Lag", y = NULL) + theme_minimal() +
    geom_hline(yintercept = 0, col = "black")
  
  print(
    grid.arrange(gg_acf, gg_pacf, ncol = 1)
  )
  
  #Pruebas de estacionariedad
  dfuller <- adf.test(ts, alternative = "stationary")$p.value
  kpss <- kpss.test(ts)$p.value
  pp <- pp.test(ts, alternative = "stationary")$p.value
  
  Pruebas_df <- data.frame(
    Pruebas = c("Dickey-Fuller", "KPSS", "Phillips-Perron"),
    P_values = c(dfuller, kpss, pp),
    H_Alt = c("Estacionaria", "No estacionaria", "Estacionaria")
  )
  
  print(Pruebas_df)
  
  #Lista de retorno
  output_list <- list(descomp_df, acf_ts, pacf_ts, Pruebas_df)
  names(output_list) <- c("Descomposicion", "ACF", "PACF", "Pruebas")
  
  return(output_list)
}

#Aplicamos
ts_analyze(AirPassengers, lag_max = 24)

#Aplicamos un log para estabilizar la varianza de la serie
log_AirPassengers <- log(AirPassengers)


ts_analyze(log_AirPassengers, lag_max = 36)

#Aplicamos una diferencia para quitar tendencia
diflog_AirPassengers <- diff(log(AirPassengers))

ts_analyze(diflog_AirPassengers, lag_max = 36)