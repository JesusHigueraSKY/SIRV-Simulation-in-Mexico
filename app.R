# app.R
library(shiny)
library(bslib)
library(deSolve)
library(ggplot2)
library(sf)
library(gganimate)
library(dplyr)
library(rnaturalearth)
library(rnaturalearthdata)

# ============================================================
#   DATOS DE ESTADOS MEXICANOS
# ============================================================
estados_data <- data.frame(
  estado = c("Aguascalientes", "Baja California", "Baja California Sur", "Campeche",
             "Chiapas", "Chihuahua", "CDMX", "Coahuila", "Colima", "Durango",
             "Guanajuato", "Guerrero", "Hidalgo", "Jalisco", "México",
             "Michoacán", "Morelos", "Nayarit", "Nuevo León", "Oaxaca",
             "Puebla", "Querétaro", "Quintana Roo", "San Luis Potosí", "Sinaloa",
             "Sonora", "Tabasco", "Tamaulipas", "Tlaxcala", "Veracruz",
             "Yucatán", "Zacatecas"),
  poblacion = c(1425607, 3769020, 798447, 928363,
                5543828, 3741869, 9209944, 3146771, 731391, 1832650,
                6166934, 3540685, 3082841, 8348151, 16992418,
                4748846, 1971520, 1235456, 5784442, 4132148,
                6583278, 2368467, 1857985, 2822255, 3026943,
                2944840, 2402598, 3527735, 1342977, 8062579,
                2320898, 1622138),
  lat = c(21.88, 30.84, 26.04, 19.83,
          16.75, 28.63, 19.43, 27.06, 19.24, 24.02,
          21.02, 17.44, 20.09, 20.66, 19.28,
          19.57, 18.68, 21.75, 25.59, 17.07,
          19.04, 20.59, 19.18, 22.16, 24.81,
          29.30, 17.84, 24.27, 19.32, 19.54,
          20.71, 22.77),
  lon = c(-102.29, -115.28, -111.67, -90.53,
          -93.11, -106.09, -99.13, -101.42, -103.72, -104.67,
          -101.26, -99.54, -98.76, -103.35, -99.74,
          -101.71, -99.10, -104.89, -99.99, -96.72,
          -98.20, -100.39, -88.30, -100.98, -107.39,
          -110.33, -92.63, -99.14, -98.24, -96.93,
          -89.09, -102.58),
  stringsAsFactors = FALSE
)

# Contorno de México
mexico_sf <- ne_countries(
  country     = "Mexico",
  scale       = "medium",
  returnclass = "sf"
)

# ============================================================
#   FUNCIÓN MODELO ESTOCÁSTICO (Binomial)
# ============================================================
simulate_stochastic <- function(N, S0, I0, R0, V0,
                                beta0, betasd, gamma, mu,
                                eta, phi, t_vac, tmax, dt = 1) {
  
  steps <- floor(tmax / dt)
  
  S <- numeric(steps)
  I <- numeric(steps)
  R <- numeric(steps)
  V <- numeric(steps)
  beta <- numeric(steps)
  
  S[1] <- S0
  I[1] <- I0
  R[1] <- R0
  V[1] <- V0
  
  for (t in 1:(steps - 1)) {
    
    beta[t] <- max(0, rnorm(1, mean = beta0, sd = betasd))
    
    p_inf <- 1 - exp(-(beta[t] * I[t] / N) * dt)
    p_rec <- 1 - exp(-gamma * dt)
    p_mu  <- 1 - exp(-mu * dt)
    
    p_vac <- ifelse((t * dt) >= t_vac, 
                    1 - exp(-phi * dt),
                    0)
    
    new_inf <- rbinom(1, S[t], p_inf)
    new_rec <- rbinom(1, I[t], p_rec)
    susceptibles_for_death <- max(0, I[t] - new_rec)
    new_mu  <- rbinom(1, susceptibles_for_death, p_mu)
    new_vac <- rbinom(1, max(0, S[t] - new_inf), p_vac)
    
    S[t + 1] <- S[t] - new_inf - new_vac
    I[t + 1] <- I[t] + new_inf - new_rec - new_mu
    R[t + 1] <- R[t] + new_rec
    V[t + 1] <- V[t] + new_vac
  }
  
  beta[steps] <- ifelse(steps > 1, beta[steps - 1], beta0)
  
  data.frame(
    time = seq(0, tmax - dt, dt)[1:steps],
    S = S, I = I, R = R, V = V, beta = beta
  )
}

# ============================================================
#   FUNCIÓN PROPAGACIÓN ESPACIAL EN MÉXICO CON β(t) OU
# ============================================================
simulate_spatial_spread <- function(estado_inicial,
                                    tiempos_beta,
                                    beta_t,
                                    gamma, mu,
                                    tmax,
                                    velocidad_difusion = 50) {
  
  tiempos <- 0:tmax
  
  beta_diaria <- approx(
    x = tiempos_beta,
    y = beta_t,
    xout = tiempos
  )$y
  
  idx_inicial <- which(estados_data$estado == estado_inicial)
  n_estados <- nrow(estados_data)
  
  infectados_matrix <- matrix(0, nrow = length(tiempos), ncol = n_estados)
  
  lat0 <- estados_data$lat[idx_inicial]
  lon0 <- estados_data$lon[idx_inicial]
  
  distancias <- sqrt((estados_data$lat - lat0)^2 + (estados_data$lon - lon0)^2)
  
  tiempo_llegada <- round(distancias * (velocidad_difusion / 10))
  tiempo_llegada[idx_inicial] <- 0
  
  for (i in 1:n_estados) {
    t_inicio <- tiempo_llegada[i]
    
    if (t_inicio < tmax) {
      N <- estados_data$poblacion[i]
      factor_pob <- log10(N / 1000000 + 1)
      
      I0 <- round(100 * exp(-distancias[i] / 8) * (1 + factor_pob))
      I0 <- max(10, min(I0, N * 0.001))
      
      S <- N - I0
      I <- I0
      R <- 0
      
      for (t in t_inicio:min(tmax, t_inicio + 200)) {
        t_idx <- t + 1
        
        beta_global_t <- beta_diaria[t_idx]
        
        beta_local <- beta_global_t * (1.5 - distancias[i] / max(distancias) * 0.5)
        beta_local <- max(beta_local, beta_global_t * 0.7)
        
        lambda <- beta_local * I / N
        
        nuevos_inf <- min(S, rpois(1, lambda * S))
        nuevos_rec <- min(I, rpois(1, gamma * I))
        nuevos_mu  <- min(
          I - nuevos_rec,
          rpois(1, mu * max(0, I - nuevos_rec))
        )
        
        S <- S - nuevos_inf
        I <- I + nuevos_inf - nuevos_rec - nuevos_mu
        R <- R + nuevos_rec
        
        S <- max(0, S)
        I <- max(0, I)
        R <- max(0, R)
        
        infectados_matrix[t_idx, i] <- I
        
        if (I < 0.5) break
      }
    }
  }
  
  resultados <- data.frame()
  
  for (t in seq_along(tiempos)) {
    temp <- estados_data
    temp$tiempo <- tiempos[t]
    temp$infectados <- infectados_matrix[t, ]
    temp$tasa_infeccion <- (temp$infectados / temp$poblacion) * 100
    resultados <- rbind(resultados, temp)
  }
  
  return(resultados)
}

# ============================================================
#   UI
# ============================================================
ui <- page_sidebar(
  
  theme = bs_theme(
    version = 5,
    bootswatch = "lux",
    base_font = font_google("Roboto"),
    heading_font = font_google("Montserrat")
  ),
  
  title = div(
    style = "padding:12px; font-size:26px; font-weight:700; color:#0d6efd; text-align:center;",
    "Comparador Epidemiológico SIR-V + Mapa México"
  ),
  
  sidebar = sidebar(
    width = "360px",
    style = "background:#ffffff; padding:18px; border-right:1px solid #e9ecef;",
    
    card(
      card_header(div(icon("sliders-h"), " Parámetros generales")),
      numericInput("N", "Población total N:", 100000, min = 1),
      numericInput("S0", "S(0):", 99985, min = 0),
      numericInput("I0", "I(0):", 15, min = 0),
      numericInput("R0", "R(0):", 0, min = 0),
      numericInput("V0", "V(0):", 0, min = 0),
      numericInput("beta0", "β base:", 0.40, min = 0),
      sliderInput("betasd", "Variabilidad σ de β:", min = 0, max = 0.2, value = 0.08),
      numericInput("gamma", "γ (recuperación):", value = 1/6, min = 0),
      numericInput("mu", "μ (mortalidad):", value = 0.001, step = 0.0001, min = 0),
      numericInput("tmax", "Tiempo máximo (días):", 160, min = 1)
    ),
    
    card(
      card_header(div(icon("syringe"), " Vacunación")),
      sliderInput("eta", "Eficacia η:", min = 0, max = 1, value = 0.8),
      sliderInput("phi", "Tasa de vacunación φ:", min = 0, max = 0.02, value = 0.005),
      numericInput("t_vac", "Inicio vacunación (día):", 15, min = 0)
    ),
    
    card(
      card_header(div(icon("chart-line"), " Híbrido OU")),
      numericInput("theta", "θ (media OU):", 0.40),
      numericInput("kappa", "κ (reversión):", 0.5),
      numericInput("sigma", "σ (ruido OU):", 0.05),
      numericInput("dt", "Δt OU:", 0.1, min = 0.01)
    ),
    
    card(
      card_header(div(icon("map-marked-alt"), " Propagación espacial")),
      selectInput("estado_inicial", "Estado inicial:",
                  choices = estados_data$estado,
                  selected = "CDMX"),
      sliderInput("velocidad", "Velocidad de difusión:",
                  min = 1, max = 20, value = 5,
                  step = 1,
                  post = " días/unidad")
    ),
    
    div(style = "padding-top:12px;",
        actionButton("run", "Ejecutar simulación",
                     class = "btn btn-primary btn-lg",
                     style = "width:100%; font-weight:600;"))
  ),
  
  layout_sidebar(
    tagList(
      div(
        style = "padding:18px;",
        card(
          full_screen = TRUE,
          card_header(div(icon("chart-area"),
                          span("Resultados", style = "margin-left:8px; font-weight:600;"))),
          
          tabsetPanel(
            
            tabPanel("Estocástico",
                     div(class = "p-3",
                         div(style = "background:white; border-radius:8px; padding:10px;",
                             plotOutput("plot_stoch", height = "350px")
                         ),
                         br(),
                         div(style = "background:white; border-radius:8px; padding:10px;",
                             plotOutput("plot_stoch_beta", height = "200px")
                         ),
                         verbatimTextOutput("summary_stoch")
                     )),
            
            tabPanel("Determinista",
                     div(class = "p-3",
                         div(style = "background:white; border-radius:8px; padding:10px;",
                             plotOutput("plot_det", height = "350px")
                         ),
                         br(),
                         div(style = "background:white; border-radius:8px; padding:10px;",
                             plotOutput("plot_det_beta", height = "200px")
                         ),
                         verbatimTextOutput("summary_det")
                     )),
            
            tabPanel("Híbrido OU",
                     div(class = "p-3",
                         div(style = "background:white; border-radius:8px; padding:10px;",
                             plotOutput("plot_hybrid", height = "350px")
                         ),
                         br(),
                         div(style = "background:white; border-radius:8px; padding:10px;",
                             plotOutput("plot_hybrid_beta", height = "200px")
                         ),
                         verbatimTextOutput("summary_hybrid")
                     )),
            
            tabPanel("Comparación",
                     div(class = "p-3",
                         div(style = "background:white; border-radius:8px; padding:15px;",
                             plotOutput("plot_both", height = "420px")
                         ),
                         verbatimTextOutput("summary_both")
                     )),
            
            tabPanel("🗺️ Mapa México",
                     div(class = "p-3",
                         div(style = "background:white; border-radius:8px; padding:15px;",
                             plotOutput("plot_mapa", height = "600px")
                         ),
                         br(),
                         uiOutput("slider_mapa"),
                         verbatimTextOutput("summary_mapa")
                     ))
          )
        )
      ),
      div(
        style = "text-align:center; margin:6px 0 10px 0; font-size:13px; color:#6c757d;",
        HTML(
          "Desarrollado por<br>
          <b>Patricio Barbosa Pérez Grovas</b><br>
          <b>Pablo Torres Dávila Galindo</b><br>
          <b>José de Jesús Higuera Alanís</b>"
        )
      )
    )
  )
)

# ============================================================
#  SERVER
# ============================================================
server <- function(input, output, session) {
  
  sims_all <- eventReactive(input$run, {
    
    N    <- input$N
    S0   <- input$S0
    I0   <- input$I0
    R0   <- input$R0
    V0   <- input$V0
    
    beta0  <- input$beta0
    betasd <- input$betasd
    gamma  <- input$gamma
    mu     <- input$mu
    eta    <- input$eta
    phi    <- input$phi
    t_vac  <- input$t_vac
    tmax   <- input$tmax
    
    # 1) Estocástico
    traj_s <- simulate_stochastic(
      N, S0, I0, R0, V0,
      beta0, betasd, gamma, mu,
      eta, phi, t_vac, tmax, dt = 1
    )
    
    # 2) Determinista
    phi_fun <- function(t) ifelse(t >= t_vac, phi, 0)
    
    sirv_det <- function(t, state, parms) {
      S <- state["S"]; I <- state["I"]
      R <- state["R"]; V <- state["V"]
      
      beta <- parms["beta"]; gamma <- parms["gamma"]
      mu   <- parms["mu"];   eta  <- parms["eta"]
      
      inf_S <- beta * S * I / N
      inf_V <- beta * (1 - eta) * V * I / N
      
      dS <- -inf_S - phi_fun(t) * S
      dV <-  phi_fun(t) * S - inf_V
      dI <-  inf_S + inf_V - (gamma + mu) * I
      dR <-  gamma * I
      
      list(c(dS, dI, dR, dV))
    }
    
    det <- ode(
      y     = c(S = S0, I = I0, R = R0, V = V0),
      times = seq(0, tmax, by = 0.1),
      func  = sirv_det,
      parms = c(beta = beta0, gamma = gamma, mu = mu, eta = eta)
    )
    
    traj_d <- as.data.frame(det)
    traj_d$beta <- beta0
    
    # 3) Híbrido OU
    theta <- input$theta
    kappa <- input$kappa
    sigma <- input$sigma
    dt    <- input$dt
    
    ts   <- seq(0, tmax, by = dt)
    S    <- S0; I <- I0; R <- R0; V <- V0; beta <- beta0
    hybrid <- data.frame(time = ts, S = NA, I = NA, R = NA, V = NA, beta = NA)
    
    for (i in seq_along(ts)) {
      t <- ts[i]
      hybrid[i, ] <- c(t, S, I, R, V, beta)
      
      dW   <- rnorm(1, 0, sqrt(dt))
      beta <- max(0, beta + kappa * (theta - beta) * dt + sigma * dW)
      
      phi_t <- ifelse(t >= t_vac, phi, 0)
      
      inf_S <- beta * S * I / N
      inf_V <- beta * (1 - eta) * V * I / N
      
      S <- S + (-inf_S - phi_t * S) * dt
      V <- V + (phi_t * S - inf_V) * dt
      I <- I + (inf_S + inf_V - (gamma + mu) * I) * dt
      R <- R + (gamma * I) * dt
      
      S <- max(0, S); I <- max(0, I); R <- max(0, R); V <- max(0, V)
    }
    
    # 4) Mapa con β(t) del OU
    mapa_data <- simulate_spatial_spread(
      estado_inicial     = input$estado_inicial,
      tiempos_beta       = hybrid$time,
      beta_t             = hybrid$beta,
      gamma              = gamma,
      mu                 = mu,
      tmax               = tmax,
      velocidad_difusion = input$velocidad
    )
    
    list(
      stochastic    = traj_s,
      deterministic = traj_d,
      hybrid        = hybrid,
      mapa          = mapa_data
    )
  })
  
  # Slider dinámico para el mapa (max = input$tmax)
  output$slider_mapa <- renderUI({
    sliderInput(
      "tiempo_mapa",
      "Día:",
      min     = 0,
      max     = input$tmax,
      value   = 0,
      step    = 1,
      animate = TRUE
    )
  })
  
  # --------------------------------------------------------
  # GRÁFICOS Y RESÚMENES
  # --------------------------------------------------------
  
  output$plot_stoch <- renderPlot({
    tr <- sims_all()$stochastic
    if (is.null(tr)) return()
    matplot(tr$time, tr[, c("S","I","R","V")], type = "l", lwd = 2,
            col = c("steelblue","firebrick","forestgreen","purple"),
            xlab = "Tiempo", ylab = "Población",
            main = "Evolución Estocástica")
    legend("topright", legend = c("S","I","R","V"), lwd = 2,
           col = c("steelblue","firebrick","forestgreen","purple"), bty = "n")
  })
  
  output$plot_stoch_beta <- renderPlot({
    tr <- sims_all()$stochastic
    if (is.null(tr)) return()
    plot(tr$time, tr$beta, type = "l", lwd = 2, main = "β(t) Estocástico",
         xlab = "Tiempo", ylab = "β")
  })
  
  output$summary_stoch <- renderPrint({
    tr <- sims_all()$stochastic
    if (is.null(tr)) { cat("Sin simulación.\n"); return() }
    if (all(is.na(tr$I))) { cat("No hay datos de infectados.\n"); return() }
    pk <- which.max(tr$I)
    cat("Pico infeccioso:", tr$I[pk], "en t =", tr$time[pk], "\n\n")
    cat("Última fila:\n")
    print(tail(tr, 1))
  })
  
  output$plot_det <- renderPlot({
    tr <- sims_all()$deterministic
    if (is.null(tr)) return()
    matplot(tr$time, tr[, c("S","I","R","V")], type="l", lwd=2,
            col = c("steelblue","firebrick","forestgreen","purple"),
            xlab = "Tiempo", ylab = "Población",
            main = "Evolución Determinista")
    legend("topright", legend = c("S","I","R","V"), lwd = 2,
           col = c("steelblue","firebrick","forestgreen","purple"), bty = "n")
  })
  
  output$plot_det_beta <- renderPlot({
    tr <- sims_all()$deterministic
    if (is.null(tr)) return()
    plot(tr$time, tr$beta, type = "l", lwd = 2, main = "β constante",
         xlab = "Tiempo", ylab = "β")
  })
  
  output$summary_det <- renderPrint({
    tr <- sims_all()$deterministic
    if (is.null(tr)) { cat("Sin simulación.\n"); return() }
    pk <- which.max(tr$I)
    cat("Pico:", tr$I[pk], "en t =", tr$time[pk], "\n\n")
    cat("Última fila:\n")
    print(tail(tr, 1))
  })
  
  output$plot_hybrid <- renderPlot({
    tr <- sims_all()$hybrid
    if (is.null(tr)) return()
    matplot(tr$time, tr[, c("S","I","R","V")], type = "l", lwd = 2,
            col = c("steelblue","firebrick","forestgreen","purple"),
            xlab = "Tiempo", ylab = "Población",
            main = "Híbrido OU")
    legend("topright", legend = c("S","I","R","V"), lwd = 2,
           col = c("steelblue","firebrick","forestgreen","purple"), bty = "n")
  })
  
  output$plot_hybrid_beta <- renderPlot({
    tr <- sims_all()$hybrid
    if (is.null(tr)) return()
    plot(tr$time, tr$beta, type = "l", lwd = 2, main = "β(t) OU",
         xlab = "Tiempo", ylab = "β")
  })
  
  output$summary_hybrid <- renderPrint({
    tr <- sims_all()$hybrid
    if (is.null(tr)) { cat("Sin simulación.\n"); return() }
    pk <- which.max(tr$I)
    cat("Pico:", tr$I[pk], "en t =", tr$time[pk], "\n\n")
    cat("Última fila:\n")
    print(tail(tr, 1))
  })
  
  output$plot_both <- renderPlot({
    sim <- sims_all()
    if (is.null(sim)) return()
    s <- sim$stochastic
    d <- sim$deterministic
    
    d2 <- d[seq(1, nrow(d), by = max(1, floor(nrow(d)/nrow(s)))), , drop = FALSE]
    
    plot(d2$time, d2$I, type = "l", col = "firebrick", lwd = 2,
         xlab = "Tiempo", ylab = "Infectados",
         main = "Comparación Estocástico vs Determinista")
    lines(s$time, s$I, col = "steelblue", lwd = 2)
    legend("topright", legend = c("Determinista","Estocástico"), 
           col = c("firebrick","steelblue"), lwd = 2, bty = "n")
  })
  
  output$summary_both <- renderPrint({
    sim <- sims_all()
    if (is.null(sim)) { cat("Sin simulación.\n"); return() }
    s <- sim$stochastic
    d <- sim$deterministic
    
    p1 <- which.max(s$I)
    p2 <- which.max(d$I)
    
    cat("Estocástico: pico =", s$I[p1], "en t =", s$time[p1], "\n")
    cat("Determinista: pico =", d$I[p2], "en t =", d$time[p2], "\n")
  })
  
  output$plot_mapa <- renderPlot({
    sim <- sims_all()
    if (is.null(sim)) return()
    
    mapa <- sim$mapa
    tiempo_sel <- input$tiempo_mapa
    
    datos_tiempo <- mapa %>% dplyr::filter(tiempo == tiempo_sel)
    
    xlims <- c(-118, -86)
    ylims <- c(14, 33)
    
    ggplot() +
      geom_sf(data = mexico_sf, fill = NA, color = "grey60", linewidth = 0.5) +
      geom_point(
        data = datos_tiempo,
        aes(x = lon, y = lat, size = infectados, color = tasa_infeccion),
        alpha = 0.7
      ) +
      geom_text(
        data = datos_tiempo,
        aes(x = lon, y = lat, label = estado),
        size = 2.5, vjust = -1.5, check_overlap = TRUE
      ) +
      scale_size_continuous(range = c(3, 25), name = "Infectados") +
      scale_color_gradient2(
        low = "green", mid = "yellow", high = "red",
        midpoint = 0.5,
        name = "Tasa (%)",
        limits = c(0, max(mapa$tasa_infeccion, na.rm = TRUE))
      ) +
      coord_sf(xlim = xlims, ylim = ylims, expand = FALSE) +
      theme_minimal() +
      labs(
        title    = paste("Propagación de Infectados en México - Día", tiempo_sel),
        subtitle = paste("Estado inicial:", input$estado_inicial),
        x = "Longitud",
        y = "Latitud"
      ) +
      theme(
        plot.title    = element_text(size = 18, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 12, hjust = 0.5),
        legend.position = "right"
      )
  })
  
  output$summary_mapa <- renderPrint({
    sim <- sims_all()
    if (is.null(sim)) { cat("Sin simulación.\n"); return() }
    
    mapa <- sim$mapa
    tiempo_sel <- input$tiempo_mapa
    
    datos_tiempo <- mapa %>% dplyr::filter(tiempo == tiempo_sel)
    
    total_inf <- sum(datos_tiempo$infectados)
    estados_afect <- sum(datos_tiempo$infectados > 0)
    
    cat("=== Resumen del Mapa ===\n")
    cat("Día:", tiempo_sel, "\n")
    cat("Total de infectados:", format(total_inf, big.mark = ","), "\n")
    cat("Estados afectados:", estados_afect, "de 32\n\n")
    
    if (total_inf > 0) {
      top5 <- datos_tiempo %>%
        arrange(desc(infectados)) %>%
        head(5) %>%
        select(estado, infectados, tasa_infeccion)
      
      cat("Top 5 estados más afectados:\n")
      print(top5, row.names = FALSE)
    }
  })
}

shinyApp(ui, server)