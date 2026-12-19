# -------------------------------------------
# MA1002B - Prof. Claudia Rangel
# Práctica clase noviembre 10, 2025
# Modelo SIR estocástico híbrido
# -------------------------------------------
set.seed(123)

# Parámetros
N = 200          # población total
S = 190          # susceptibles iniciales
I = 10           # infectados iniciales
R = 0            # recuperados iniciales
V = 0            # vacunados iniciales
beta = 0.4       # tasa de infección
gamma = 0.1      # tasa de recuperación
phi = 0.1       #tasa de vacunación
t = 0; tmax = 160

# Registro de trayectoria
data = data.frame(t, S, I, R, V)

while (t < tmax && I > 0) {
  # Tasa total de eventos
  rate_infect = beta * S * I / N
  rate_recover = gamma * I
  rate_vac = phi * S+R
  rate_total = rate_infect + rate_recover + rate_vac
  
  if (rate_total == 0) break
  
  # Utilizaremos variables aleatorias de distribución Exp(lambda) para modelar
  # los intervalos de tiempo hasta el próximo evento, donde evento es un nuevo 
  # infectado o recuperado o según sea el caso de cada modelo
  dt = rexp(1, rate_total)
  t = t + dt
  
  # En cada paso, número de eventos ~ Binomial(1,p) donde p se
  # interpreta como probabilidades de ocurrencia dentro de dt
  new_infections = rbinom(1, S, 1 - exp(-beta * I * dt / N))
  new_recoveries = rbinom(1, I, 1 - exp(-gamma * dt))
  new_vacunados = rbinom(1, S, 1 - exp(-phi * dt))
  
  # Actualización de estados (asegurando que no sean negativos)
  new_infections = min(new_infections, S)
  new_recoveries = min(new_recoveries, I)
  new_vacunados = min(new_vacunados, S)
  S = S - new_infections - new_vacunados
  I = I + new_infections - new_recoveries
  R = R + new_recoveries
  V = V + new_vacunados
  
  # Generamos la tabla de ocurrencias de cada estado
  data = rbind(data, c(t, S, I, R, V))
}

# Gráfica de resultados
matplot(data$t, data[,2:5], type = "l", lwd = 2, col = c("blue", "red", "green", "purple"),
        xlab = "Tiempo", ylab = "Número de individuos",
        main = "Modelo SIR estocástico (Exponencial + Binomial)")
legend("right", legend = c("Susceptibles", "Infectados", "Recuperados"),
       col = c("blue","red","green","purple"), lwd = 2)
