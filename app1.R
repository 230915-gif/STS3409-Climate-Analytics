# ============================================================
# STS3409 - TROPICAL CLIMATE ANALYTICS DASHBOARD
# UNIVERSITI PUTRA MALAYSIA
# ============================================================

library(shiny)
library(ggplot2)
library(dplyr)
library(DT)

# ============================================================
# 1. IMPORT AND PREPARE DATA
# ============================================================

data_file <- "timor_leste_clean.csv"

if (!file.exists(data_file)) {
  stop("Cannot find timor_leste_clean.csv. Put it in the same folder as app.R.")
}

climate_data <- read.csv(
  data_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "date", "temp_c", "rain_mm_day", "evap_mm_day"
)

missing_columns <- setdiff(required_columns, names(climate_data))

if (length(missing_columns) > 0) {
  stop(paste("Missing columns:", paste(missing_columns, collapse = ", ")))
}


climate_data <- read.csv(
  data_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Date format: D/M/YYYY
climate_data$date <- as.Date(
  trimws(as.character(climate_data$date)),
  format = "%Y-%m-%d"
)

if (all(is.na(climate_data$date))) {
  stop("Date conversion failed. Check the date column in your CSV.")
}

climate_data <- climate_data %>%
  mutate(
    temp_c = as.numeric(temp_c),
    rain_mm_day = as.numeric(rain_mm_day),
    evap_mm_day = as.numeric(evap_mm_day),
    year = as.integer(format(date, "%Y")),
    month = as.integer(format(date, "%m"))
  ) %>%
  filter(!is.na(date)) %>%
  arrange(date)

if (!("season" %in% names(climate_data))) {
  
  climate_data <- climate_data %>%
    mutate(
      season = ifelse(
        month %in% c(12, 1, 2, 3, 4),
        "Wet Season (Dec-Apr)",
        "Dry Season (May-Nov)"
      )
    )
  
} else {
  
  climate_data$season <- as.character(climate_data$season)
  
  climate_data$season <- ifelse(
    grepl("wet", climate_data$season, ignore.case = TRUE),
    "Wet Season (Dec-Apr)",
    ifelse(
      grepl("dry", climate_data$season, ignore.case = TRUE),
      "Dry Season (May-Nov)",
      climate_data$season
    )
  )
  
}

climate_data$season <- factor(
  climate_data$season,
  levels = c(
    "Dry Season (May-Nov)",
    "Wet Season (Dec-Apr)"
  )
)

climate_data <- climate_data %>%
  select(-month)

if (nrow(climate_data) < 2) {
  stop("Not enough valid observations.")
}

available_years <- sort(unique(climate_data$year))

year_min <- min(available_years)
year_max <- max(available_years)

variable_labels <- c(
  temp_c = "Temperature (°C)",
  rain_mm_day = "Rainfall (mm/day)",
  evap_mm_day = "Evaporation (mm/day)"
)

season_colours <- c(
  "Dry Season (May-Nov)" = "#F4A261",
  "Wet Season (Dec-Apr)" = "#38A6C8"
)

# ============================================================
# 2. NEGATIVE LOG-LIKELIHOOD FUNCTIONS
# ============================================================

normal_nll <- function(par, x) {
  
  mu <- par[1]
  sigma <- exp(par[2])
  
  if (!is.finite(sigma) || sigma <= 0) return(Inf)
  
  -sum(dnorm(x, mu, sigma, log = TRUE))
}

gamma_nll <- function(par, x) {
  
  shape <- exp(par[1])
  rate <- exp(par[2])
  
  if (!is.finite(shape) || !is.finite(rate)) return(Inf)
  
  -sum(dgamma(x, shape, rate, log = TRUE))
}

weibull_nll <- function(par, x) {
  
  shape <- exp(par[1])
  scale <- exp(par[2])
  
  if (!is.finite(shape) || !is.finite(scale)) return(Inf)
  
  -sum(dweibull(x, shape, scale, log = TRUE))
}

# ============================================================
# 3. DISTRIBUTION HELPERS
# ============================================================

get_density <- function(x, estimates, distribution) {
  
  if (distribution == "Normal") {
    
    dnorm(x, estimates[1], estimates[2])
    
  } else if (distribution == "Gamma") {
    
    dgamma(x, shape = estimates[1], rate = estimates[2])
    
  } else {
    
    dweibull(x, shape = estimates[1], scale = estimates[2])
    
  }
}

get_cdf <- function(x, estimates, distribution) {
  
  if (distribution == "Normal") {
    
    pnorm(x, estimates[1], estimates[2])
    
  } else if (distribution == "Gamma") {
    
    pgamma(x, shape = estimates[1], rate = estimates[2])
    
  } else {
    
    pweibull(x, shape = estimates[1], scale = estimates[2])
    
  }
}

get_quantile <- function(p, estimates, distribution) {
  
  if (distribution == "Normal") {
    
    qnorm(p, estimates[1], estimates[2])
    
  } else if (distribution == "Gamma") {
    
    qgamma(p, shape = estimates[1], rate = estimates[2])
    
  } else {
    
    qweibull(p, shape = estimates[1], scale = estimates[2])
    
  }
}

# ============================================================
# 4. MAXIMUM LIKELIHOOD ESTIMATION
# ============================================================

fit_distribution <- function(x, distribution) {
  
  x <- x[is.finite(x)]
  
  if (distribution != "Normal") {
    x <- x[x > 0]
  }
  
  if (length(x) < 2) {
    stop("Insufficient valid observations.")
  }
  
  if (distribution == "Normal") {
    
    nll <- normal_nll
    
    start <- c(
      mean(x),
      log(sd(x))
    )
    
    parameter_names <- c(
      "Mean",
      "Standard Deviation"
    )
    
    transform_parameters <- function(par) {
      c(par[1], exp(par[2]))
    }
    
  } else if (distribution == "Gamma") {
    
    nll <- gamma_nll
    
    start <- c(
      log(2),
      log(2 / mean(x))
    )
    
    parameter_names <- c("Shape", "Rate")
    
    transform_parameters <- function(par) {
      exp(par)
    }
    
  } else {
    
    nll <- weibull_nll
    
    start <- c(
      log(2),
      log(mean(x))
    )
    
    parameter_names <- c("Shape", "Scale")
    
    transform_parameters <- function(par) {
      exp(par)
    }
    
  }
  
  fit <- optim(
    par = start,
    fn = nll,
    x = x,
    method = "BFGS",
    hessian = TRUE,
    control = list(
      maxit = 5000,
      reltol = 1e-12
    )
  )
  
  estimates <- transform_parameters(fit$par)
  names(estimates) <- parameter_names
  
  score_function <- function(par, x) {
    
    score <- numeric(length(par))
    
    for (i in seq_along(par)) {
      
      h <- 1e-5 * max(1, abs(par[i]))
      
      plus <- par
      minus <- par
      
      plus[i] <- plus[i] + h
      minus[i] <- minus[i] - h
      
      score[i] <- -(
        nll(plus, x) - nll(minus, x)
      ) / (2 * h)
    }
    
    score
  }
  
  score <- score_function(fit$par, x)
  
  score_root_fit <- optim(
    par = fit$par,
    fn = function(par) {
      s <- score_function(par, x)
      
      if (any(!is.finite(s))) {
        return(1e100)
      }
      
      sum(s^2)
    },
    method = "BFGS",
    control = list(
      maxit = 5000,
      reltol = 1e-12
    )
  )
  
  score_root <- score_function(score_root_fit$par, x)
  
  score_root_norm <- sqrt(sum(score_root^2))
  
  names(score) <- paste0("Score_", seq_along(score))
  names(score_root) <- paste0("Root_Score_", seq_along(score_root))
  
  fisher <- fit$hessian
  
  covariance_eta <- tryCatch(
    solve(fisher),
    error = function(e) NULL
  )
  
  if (
    is.null(covariance_eta) ||
    any(!is.finite(covariance_eta)) ||
    any(diag(covariance_eta) <= 0)
  ) {
    stop("Invalid Fisher Information matrix.")
  }
  
  jacobian <- diag(length(estimates))
  
  if (distribution == "Normal") {
    jacobian[2, 2] <- estimates[2]
  } else {
    diag(jacobian) <- estimates
  }
  
  covariance_original <-
    jacobian %*% covariance_eta %*% t(jacobian)
  
  standard_errors <- sqrt(diag(covariance_original))
  
  inference <- data.frame(
    Parameter = parameter_names,
    Estimate = as.numeric(estimates),
    Standard_Error = as.numeric(standard_errors),
    Lower_95_CI = as.numeric(estimates - 1.96 * standard_errors),
    Upper_95_CI = as.numeric(estimates + 1.96 * standard_errors)
  )
  
  list(
    x = x,
    nll = nll,
    fit = fit,
    estimates = estimates,
    parameter_names = parameter_names,
    log_likelihood = -fit$value,
    score = score,
    score_root = score_root,
    score_root_norm = score_root_norm,
    score_root_parameters = score_root_fit$par,
    fisher = fisher,
    covariance_eta = covariance_eta,
    inference = inference,
    convergence = fit$convergence,
    distribution = distribution
  )
}

# ============================================================
# 5. PROFILE LIKELIHOOD CONFIDENCE INTERVALS
# ============================================================

profile_ci <- function(result) {
  
  mle <- result$fit$par
  x <- result$x
  nll <- result$nll
  covariance <- result$covariance_eta
  
  threshold <- result$fit$value +
    qchisq(0.95, df = 1) / 2
  
  profile_nll <- function(fixed_value, parameter_index) {
    
    nuisance_index <- setdiff(1:2, parameter_index)
    
    objective <- function(nuisance_value) {
      
      par <- mle
      par[parameter_index] <- fixed_value
      par[nuisance_index] <- nuisance_value
      
      nll(par, x)
    }
    
    optim(
      mle[nuisance_index],
      objective,
      method = "BFGS"
    )$value
  }
  
  endpoint <- function(j, direction) {
    
    se <- sqrt(covariance[j, j])
    
    if (!is.finite(se) || se <= 0) return(NA_real_)
    
    fn <- function(v) profile_nll(v, j) - threshold
    
    distances <- se * c(
      .25, .5, .75, 1, 1.5, 2,
      3, 4, 6, 8, 12, 16
    )
    
    previous <- mle[j]
    previous_value <- fn(previous)
    
    for (d in distances) {
      
      current <- mle[j] + direction * d
      
      current_value <- tryCatch(
        fn(current),
        error = function(e) NA_real_
      )
      
      if (
        is.finite(current_value) &&
        is.finite(previous_value) &&
        previous_value <= 0 &&
        current_value >= 0
      ) {
        
        return(
          tryCatch(
            uniroot(fn, sort(c(previous, current)))$root,
            error = function(e) NA_real_
          )
        )
      }
      
      previous <- current
      previous_value <- current_value
    }
    
    NA_real_
  }
  
  ans <- vector("list", 2)
  
  for (j in 1:2) {
    
    lo <- endpoint(j, -1)
    hi <- endpoint(j, 1)
    
    if (result$distribution == "Normal" && j == 1) {
      
      lo_out <- lo
      hi_out <- hi
      
    } else {
      
      lo_out <- if (is.finite(lo)) exp(lo) else NA_real_
      hi_out <- if (is.finite(hi)) exp(hi) else NA_real_
      
    }
    
    ans[[j]] <- data.frame(
      Parameter = result$parameter_names[j],
      Estimate = as.numeric(result$estimates[j]),
      Profile_Lower_95_CI = lo_out,
      Profile_Upper_95_CI = hi_out
    )
  }
  
  do.call(rbind, ans)
}

# ============================================================
# 6. LIKELIHOOD SURFACE
# ============================================================

calculate_surface <- function(x, distribution) {
  
  result <- fit_distribution(x, distribution)
  
  fit <- result$fit
  covariance <- result$covariance_eta
  
  eta1 <- seq(
    fit$par[1] - 3.5 * sqrt(covariance[1, 1]),
    fit$par[1] + 3.5 * sqrt(covariance[1, 1]),
    length.out = 65
  )
  
  eta2 <- seq(
    fit$par[2] - 3.5 * sqrt(covariance[2, 2]),
    fit$par[2] + 3.5 * sqrt(covariance[2, 2]),
    length.out = 65
  )
  
  grid <- expand.grid(
    Eta1 = eta1,
    Eta2 = eta2
  )
  
  grid$LogLikelihood <- mapply(
    function(a, b) {
      -result$nll(c(a, b), result$x)
    },
    grid$Eta1,
    grid$Eta2
  )
  
  grid$Delta <- 2 * (
    result$log_likelihood - grid$LogLikelihood
  )
  
  if (distribution == "Normal") {
    
    grid$Parameter1 <- grid$Eta1
    grid$Parameter2 <- exp(grid$Eta2)
    
    axis1 <- eta1
    axis2 <- exp(eta2)
    
  } else {
    
    grid$Parameter1 <- exp(grid$Eta1)
    grid$Parameter2 <- exp(grid$Eta2)
    
    axis1 <- exp(eta1)
    axis2 <- exp(eta2)
    
  }
  
  z_matrix <- matrix(
    grid$LogLikelihood,
    nrow = length(eta1),
    ncol = length(eta2)
  )
  
  list(
    grid = grid,
    result = result,
    axis1 = axis1,
    axis2 = axis2,
    z_matrix = z_matrix,
    mle1 = result$estimates[1],
    mle2 = result$estimates[2]
  )
}

# ============================================================
# 7. USER INTERFACE
# ============================================================

ui <- fluidPage(
  
  tags$head(
    
    tags$title("Tropical Climate Analytics"),
    
    tags$style(HTML("

      @import url('https://fonts.googleapis.com/css2?family=Poppins:wght@300;400;500;600;700;800&display=swap');

      body {
        font-family: 'Poppins', sans-serif;
        background: #F3F7FA;
        color: #243447;
      }

      .main-header {
        background: linear-gradient(120deg,#102A43,#176B70,#20A39E);
        color: white;
        padding: 38px;
        border-radius: 20px;
        margin: 20px 0 25px;
        box-shadow: 0 10px 30px rgba(16,42,67,.18);
        animation: fadeIn 1.2s ease;
      }

      .main-header h1 {
        font-weight: 800;
        font-size: 32px;
        margin: 10px 0;
      }

      .main-header p {
        font-size: 14px;
        opacity: .95;
        line-height: 1.9;
      }

      .header-content {
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 25px;
      }

      .dashboard-subtitle {
        letter-spacing: 2px;
        text-transform: uppercase;
        font-size: 11px;
        font-weight: 600;
        color: #B8E7E5;
      }

      /* WEATHER ANIMATION */

      .weather-animation {
        position: relative;
        width: 150px;
        height: 120px;
        flex: 0 0 150px;
        text-align: center;
      }

      .weather-cloud {
        display: block;
        font-size: 55px;
        animation: cloudFloat 3s ease-in-out infinite;
        filter: drop-shadow(0 5px 5px rgba(255,255,255,.2));
      }

      .rain-drop {
        position: absolute;
        top: 60px;
        font-size: 19px;
        opacity: 0;
        animation: rainFall 1.3s linear infinite;
      }

      .rain-drop.one { left: 25px; animation-delay: 0s; }
      .rain-drop.two { left: 60px; animation-delay: .4s; }
      .rain-drop.three { left: 95px; animation-delay: .8s; }

      .sun-decoration {
        position: absolute;
        right: 0;
        top: -12px;
        font-size: 26px;
        animation: sunRotate 10s linear infinite;
      }

      @keyframes cloudFloat {
        0%,100% { transform: translateY(0); }
        50% { transform: translateY(-8px); }
      }

      @keyframes rainFall {
        0% { transform: translateY(-5px); opacity: 0; }
        25% { opacity: 1; }
        100% { transform: translateY(40px); opacity: 0; }
      }

      @keyframes sunRotate {
        from { transform: rotate(0deg); }
        to { transform: rotate(360deg); }
      }

      /* SECTIONS */

      .content-section {
        background: #FBFDFE;
        border: 1px solid #E5EEF2;
        border-radius: 15px;
        padding: 23px;
        margin: 20px 0 25px;
        transition: all .3s ease;
      }

      .content-section:hover {
        box-shadow: 0 8px 22px rgba(32,163,158,.09);
        transform: translateY(-2px);
      }

      .content-section h4 {
        margin-top: 4px;
        margin-bottom: 15px;
      }

      .plot-card {
        background: white;
        border: 1px solid #E5EEF2;
        border-radius: 13px;
        padding: 16px;
        margin-bottom: 18px;
        box-shadow: 0 3px 12px rgba(16,42,67,.04);
        transition: all .3s ease;
      }

      .plot-card:hover {
        transform: translateY(-4px);
        box-shadow: 0 10px 24px rgba(16,42,67,.10);
      }

      .data-table-wrap {
        background: white;
        border: 1px solid #E5EEF2;
        border-radius: 12px;
        padding: 14px;
        margin: 12px 0;
      }

      .section-note {
        color: #829AB1;
        font-size: 12px;
        margin-top: 6px;
      }

      .section-heading {
        font-weight: 700;
        color: #102A43;
        margin-bottom: 8px;
      }

      /* SUMMARY CARDS */

      .stat-card {
        background: white;
        border: 1px solid #E5EEF2;
        border-left: 5px solid #20A39E;
        border-radius: 13px;
        padding: 18px;
        margin-bottom: 18px;
        box-shadow: 0 5px 18px rgba(16,42,67,.06);
        transition: all .3s ease;
      }

      .stat-card:hover {
        transform: translateY(-4px);
      }

      .stat-label {
        color: #829AB1;
        font-size: 11px;
        font-weight: 600;
        text-transform: uppercase;
        letter-spacing: 1px;
      }

      .stat-value {
        color: #102A43;
        font-size: 23px;
        font-weight: 800;
        margin-top: 5px;
      }

      /* NAVIGATION */

      .nav-tabs {
        border-bottom: 2px solid #DCE6EC;
      }

      .nav-tabs>li>a {
        color: #486581;
        font-weight: 600;
        border-radius: 10px 10px 0 0;
        transition: all .3s ease;
      }

      .nav-tabs>li>a:hover {
        background: #DFF4F1;
        color: #087E8B;
      }

      .nav-tabs>li.active>a,
      .nav-tabs>li.active>a:hover,
      .nav-tabs>li.active>a:focus {
        background: #176B70;
        color: white;
        border: 1px solid #176B70;
      }

      .tab-content {
        background: white;
        padding: 25px;
        border-radius: 0 0 15px 15px;
        box-shadow: 0 5px 20px rgba(16,42,67,.06);
        animation: fadeIn .6s ease;
      }

      h3 {
        color: #176B70;
        font-weight: 700;
      }

      h4 {
        color: #243B53;
        font-weight: 600;
      }

      .btn {
        background: #176B70;
        color: white;
        border: 0;
        border-radius: 9px;
        padding: 9px 18px;
        font-weight: 600;
        transition: all .3s ease;
      }

      .btn:hover {
        background: #102A43;
        color: white;
        transform: translateY(-2px);
      }

      .form-control {
        border-radius: 8px;
        border: 1px solid #D9E2EC;
      }

      /* SEARCHABLE YEAR SELECTOR */

      .selectize-input {
        border: 1px solid #D9E2EC !important;
        border-radius: 9px !important;
        min-height: 42px;
        padding: 10px 12px !important;
        box-shadow: none !important;
      }

      .selectize-input.focus {
        border-color: #20A39E !important;
        box-shadow: 0 0 0 2px rgba(32,163,158,.12) !important;
      }

      .selectize-dropdown {
        border-radius: 8px;
        border-color: #D9E2EC;
      }

      /* TABLE */

      table.dataTable {
        width: 100% !important;
      }

      table.dataTable thead th {
        background: #EAF5F5;
        color: #176B70;
        font-weight: 700;
        border-bottom: 2px solid #D4E7E8;
      }

      table.dataTable tbody tr:hover {
        background: #F0FAF9 !important;
      }

      /* TEAM CARDS */

      .team-card {
        background: white;
        border: 1px solid #E1EBEF;
        border-radius: 16px;
        padding: 25px 18px;
        text-align: center;
        min-height: 190px;
        box-shadow: 0 5px 18px rgba(16,42,67,.07);
        transition: all .35s ease;
        margin-bottom: 20px;
      }

      .team-card:hover {
        transform: translateY(-8px);
        box-shadow: 0 14px 28px rgba(16,42,67,.14);
      }

      .team-number {
        background: #DFF4F1;
        color: #176B70;
        width: 48px;
        height: 48px;
        line-height: 48px;
        border-radius: 50%;
        margin: 0 auto 15px;
        font-size: 18px;
        font-weight: 800;
        transition: .3s ease;
      }

      .team-card:hover .team-number {
        transform: rotate(10deg) scale(1.1);
      }

      .team-name {
        color: #102A43;
        font-size: 14px;
        font-weight: 700;
        line-height: 1.6;
      }

      .team-matric {
        color: #829AB1;
        font-size: 13px;
        margin-top: 8px;
      }

      @keyframes fadeIn {
        from { opacity: 0; transform: translateY(15px); }
        to { opacity: 1; transform: translateY(0); }
      }

      @media(max-width:768px) {
        .main-header h1 { font-size: 24px; }
        .tab-content { padding: 15px; }
        .header-content { display: block; }
        .weather-animation { margin: 12px auto 0; }
      }

    "))
  ),
  
  # HEADER
  
  div(
    class = "main-header",
    
    div(
      class = "header-content",
      
      div(
        div(
          class = "dashboard-subtitle",
          "STS3409 | COMPUTATIONAL STATISTICS"
        ),
        
        h1("🌦️ Climate Analytics Dashboard"),
        
        p(
          "🌍 Interactive Maximum Likelihood Estimation",
          br(),
          "☀️ Timor-Leste Climate Indicators",
          br(),
          "🌧️ Understanding Climate Through Statistics"
        )
      ),
      
      div(
        class = "weather-animation",
        
        span(class = "sun-decoration", "☀️"),
        span(class = "weather-cloud", "☁️"),
        span(class = "rain-drop one", "💧"),
        span(class = "rain-drop two", "💧"),
        span(class = "rain-drop three", "💧")
      )
    )
  ),
  
  # MAIN TABS
  
  tabsetPanel(
    id = "main_tabs",
    
    # ========================================================
    # TAB 1: DATA EXPLORER
    # ========================================================
    
    tabPanel(
      "🌍 Data Explorer",
      
      br(),
      
      h3("🌍 Timor-Leste Climate Data"),
      
      p("Explore daily climate observations, distributions and seasonal patterns."),
      
      div(
        class = "content-section",
        
        h4("📅 Select Climate Years"),
        
        p(
          class = "section-note",
          "Search and select one or more years to explore the climate data."
        ),
        
        selectizeInput(
          "year_selection",
          "Search or Select Year:",
          choices = as.character(available_years),
          selected = as.character(available_years),
          multiple = TRUE,
          options = list(
            placeholder = "Type a year to search...",
            plugins = list("remove_button"),
            maxOptions = 100
          )
        ),
        
        actionButton("select_all_years", "🌍 Select All Years"),
        actionButton("clear_years", "🧹 Clear Selection")
      ),
      
      fluidRow(
        
        column(
          4,
          div(
            class = "stat-card",
            div(class = "stat-label", "📊 Total Observations"),
            div(class = "stat-value", textOutput("selected_n", inline = TRUE))
          )
        ),
        
        column(
          4,
          div(
            class = "stat-card",
            div(class = "stat-label", "🌱 First Selected Year"),
            div(class = "stat-value", textOutput("selected_start", inline = TRUE))
          )
        ),
        
        column(
          4,
          div(
            class = "stat-card",
            div(class = "stat-label", "🌤️ Last Selected Year"),
            div(class = "stat-value", textOutput("selected_end", inline = TRUE))
          )
        )
      ),
      
      div(
        class = "content-section",
        
        h4("📋 Climate Data Table"),
        
        p(
          class = "section-note",
          "Search, sort and browse the daily climate observations."
        ),
        
        div(
          class = "data-table-wrap",
          DTOutput("climate_table")
        )
      ),
      
      div(
        class = "content-section",
        
        h4("🌡️ Daily Climate Time Series"),
        
        fluidRow(
          column(
            6,
            div(
              class = "plot-card",
              h4("🌡️ Temperature"),
              plotOutput("temp_plot", height = "300px")
            )
          ),
          
          column(
            6,
            div(
              class = "plot-card",
              h4("🌧️ Rainfall"),
              plotOutput("rain_plot", height = "300px")
            )
          )
        ),
        
        div(
          class = "plot-card",
          h4("💧 Evaporation"),
          plotOutput("evap_plot", height = "300px")
        )
      ),
      
      div(
        class = "content-section",
        
        h4("📊 Climate Variable Distributions"),
        
        fluidRow(
          column(
            4,
            div(
              class = "plot-card",
              h4("🌡️ Temperature"),
              plotOutput("temp_hist", height = "260px")
            )
          ),
          
          column(
            4,
            div(
              class = "plot-card",
              h4("🌧️ Rainfall"),
              plotOutput("rain_hist", height = "260px")
            )
          ),
          
          column(
            4,
            div(
              class = "plot-card",
              h4("💧 Evaporation"),
              plotOutput("evap_hist", height = "260px")
            )
          )
        )
      ),
      
      div(
        class = "content-section",
        
        h4("🌤️ Seasonal Comparison"),
        
        fluidRow(
          column(
            4,
            div(
              class = "plot-card",
              h4("☀️ Temperature by Season"),
              plotOutput("temp_season", height = "280px")
            )
          ),
          
          column(
            4,
            div(
              class = "plot-card",
              h4("🌧️ Rainfall by Season"),
              plotOutput("rain_season", height = "280px")
            )
          ),
          
          column(
            4,
            div(
              class = "plot-card",
              h4("🌿 Evaporation by Season"),
              plotOutput("evap_season", height = "280px")
            )
          )
        )
      ),
      
      p(
        "The year selection filters Data Explorer only. MLE and inference use the full dataset.",
        style = "color:#829AB1;font-size:12px;"
      )
    ),
    
    # ========================================================
    # TAB 2: MLE ENGINE
    # ========================================================
    
    tabPanel(
      "📊 MLE Engine",
      
      br(),
      
      h3("📊 Maximum Likelihood Estimation"),
      
      div(
        class = "content-section",
        
        fluidRow(
          column(
            5,
            selectInput(
              "variable",
              "Select Climate Variable:",
              choices = c(
                "🌡️ Temperature" = "temp_c",
                "🌧️ Rainfall" = "rain_mm_day",
                "💧 Evaporation" = "evap_mm_day"
              )
            )
          ),
          
          column(
            5,
            selectInput(
              "distribution",
              "Select Probability Distribution:",
              choices = c("Normal", "Gamma", "Weibull")
            )
          ),
          
          column(
            2,
            br(),
            actionButton("run_mle", "🚀 Run MLE")
          )
        )
      ),
      
      div(
        class = "content-section",
        
        h4("📈 MLE Results"),
        verbatimTextOutput("mle_results"),
        
        hr(),
        
        h4("🎯 Score Function at the MLE"),
        verbatimTextOutput("score_results"),
        
        hr(),
        
        h4("📐 Observed Fisher Information Matrix"),
        verbatimTextOutput("fisher_results"),
        
        hr(),
        
        h4("📊 Standard Errors and Wald 95% Confidence Intervals"),
        tableOutput("inference_table")
      )
    ),
    
    # ========================================================
    # TAB 3: LIKELIHOOD SURFACES
    # ========================================================
    
    tabPanel(
      "📈 Likelihood Surfaces",
      
      br(),
      
      h3("📈 Likelihood Surface Analysis"),
      
      div(
        class = "content-section",
        
        fluidRow(
          column(
            5,
            selectInput(
              "surface_variable",
              "Select Climate Variable:",
              choices = c(
                "🌡️ Temperature" = "temp_c",
                "🌧️ Rainfall" = "rain_mm_day",
                "💧 Evaporation" = "evap_mm_day"
              )
            )
          ),
          
          column(
            5,
            selectInput(
              "surface_distribution",
              "Select Probability Distribution:",
              choices = c("Normal", "Gamma", "Weibull")
            )
          ),
          
          column(
            2,
            br(),
            actionButton("run_surface", "✨ Generate")
          )
        )
      ),
      
      div(
        class = "content-section",
        
        h4("🗺️ 2D Log-Likelihood Contour Plot"),
        plotOutput("likelihood_contour", height = "450px"),
        
        hr(),
        
        h4("🏔️ 3D Log-Likelihood Surface Plot"),
        plotOutput("likelihood_3d", height = "480px"),
        
        hr(),
        
        h4("🎯 Maximum Likelihood Estimates"),
        verbatimTextOutput("surface_mle")
      )
    ),
    
    # ========================================================
    # TAB 4: INFERENCE AND DIAGNOSTICS
    # ========================================================
    
    tabPanel(
      "🔬 Inference & Diagnostics",
      
      br(),
      
      h3("🔬 Inference and Model Diagnostics"),
      
      div(
        class = "content-section",
        
        fluidRow(
          column(
            5,
            selectInput(
              "diag_variable",
              "Select Climate Variable:",
              choices = c(
                "🌡️ Temperature" = "temp_c",
                "🌧️ Rainfall" = "rain_mm_day",
                "💧 Evaporation" = "evap_mm_day"
              )
            )
          ),
          
          column(
            5,
            selectInput(
              "diag_distribution",
              "Select Probability Distribution:",
              choices = c("Normal", "Gamma", "Weibull")
            )
          ),
          
          column(
            2,
            br(),
            actionButton("run_diagnostics", "🔍 Run")
          )
        )
      ),
      
      div(
        class = "content-section",
        
        h4("📊 Fitted Density over Histogram"),
        plotOutput("density_plot", height = "350px"),
        
        hr(),
        
        h4("📍 Q-Q Plot"),
        plotOutput("qq_plot", height = "350px"),
        
        hr(),
        
        h4("📈 Empirical CDF and Fitted CDF"),
        plotOutput("cdf_plot", height = "350px"),
        
        hr(),
        
        h4("🔎 Residual Diagnostic Plot"),
        plotOutput("residual_plot", height = "350px")
      ),
      
      div(
        class = "content-section",
        
        h4("📐 Wald 95% Confidence Intervals"),
        tableOutput("diag_wald"),
        
        hr(),
        
        h4("🎯 Profile Likelihood 95% Confidence Intervals"),
        tableOutput("profile_table"),
        
        hr(),
        
        h4("⚖️ Comparison of Confidence Intervals"),
        tableOutput("ci_comparison"),
        
        hr(),
        
        h4("📝 Diagnostic Summary"),
        verbatimTextOutput("diagnostic_summary")
      )
    ),
    
    # ========================================================
    # TAB 5: OUR TEAM
    # ========================================================
    
    tabPanel(
      "👩‍💻 Our Team",
      
      br(),
      
      div(
        style = "text-align:center;margin-bottom:30px;",
        
        h2(
          "💚 Meet Our Team 🌸",
          class = "section-heading"
        ),
        
        p(
          "✨ The people behind this climate analytics project ✨",
          style = "color:#829AB1;"
        )
      ),
      
      fluidRow(
        column(
          4,
          div(
            class = "team-card",
            div(class = "team-number", "01"),
            div(class = "team-name", "AINA ADYRIANA BINTI ABU BAKAR"),
            div(class = "team-matric", "Matric No: 230915")
          )
        ),
        
        column(
          4,
          div(
            class = "team-card",
            div(class = "team-number", "02"),
            div(class = "team-name", "MUHAMMAD IMAN FAHMI BIN ZULKIFLI"),
            div(class = "team-matric", "Matric No: 230686")
          )
        ),
        
        column(
          4,
          div(
            class = "team-card",
            div(class = "team-number", "03"),
            div(class = "team-name", "NURIN IMANI BINTI NASIR"),
            div(class = "team-matric", "Matric No: 222398")
          )
        )
      ),
      
      br(),
      
      div(
        style = "text-align:center;padding:20px;color:#829AB1;",
        
        "🌍 UNIVERSITI PUTRA MALAYSIA",
        
        br(),
        
        "🌦️ STS3409 | Group Assignment 1"
      )
    )
  )
)

# ============================================================

server <- function(input, output, session) {
  
  # ==========================================================
  # YEAR SELECTION
  # ==========================================================
  
  observeEvent(input$select_all_years, {
    
    updateSelectizeInput(
      session,
      "year_selection",
      selected = as.character(available_years)
    )
    
  })
  
  observeEvent(input$clear_years, {
    
    updateSelectizeInput(
      session,
      "year_selection",
      selected = character(0)
    )
    
  })
  
  selected_data <- reactive({
    
    selected_years <- input$year_selection
    
    if (is.null(selected_years) || length(selected_years) == 0) {
      return(climate_data)
    }
    
    climate_data %>%
      filter(year %in% as.integer(selected_years))
    
  })
  
  # ==========================================================
  # SUMMARY CARDS
  # ==========================================================
  
  output$selected_n <- renderText({
    
    format(nrow(selected_data()), big.mark = ",")
    
  })
  
  output$selected_start <- renderText({
    
    if (nrow(selected_data()) == 0) return("-")
    
    min(selected_data()$year, na.rm = TRUE)
    
  })
  
  output$selected_end <- renderText({
    
    if (nrow(selected_data()) == 0) return("-")
    
    max(selected_data()$year, na.rm = TRUE)
    
  })
  
  # ==========================================================
  # CLIMATE DATA TABLE
  # ==========================================================
  
  output$climate_table <- renderDT({
    
    display_data <- selected_data() %>%
      transmute(
        Date = format(date, "%Y-%m-%d"),
        Year = year,
        `Temperature (°C)` = round(temp_c, 2),
        `Rainfall (mm/day)` = round(rain_mm_day, 2),
        `Evaporation (mm/day)` = round(evap_mm_day, 2),
        Season = as.character(season)
      )
    
    datatable(
      display_data,
      rownames = FALSE,
      options = list(
        pageLength = 10,
        lengthMenu = c(10, 20, 50),
        scrollX = TRUE,
        autoWidth = TRUE,
        searching = TRUE,
        ordering = TRUE,
        dom = "ftip",
        language = list(
          search = "Search records:",
          emptyTable = "No climate records available.",
          zeroRecords = "No matching records found."
        )
      ),
      class = "stripe hover compact"
    )
    
  })
  
  # ==========================================================
  # TIME SERIES PLOTS
  # ==========================================================
  
  output$temp_plot <- renderPlot({
    
    req(nrow(selected_data()) > 0)
    
    ggplot(
      selected_data(),
      aes(x = date, y = temp_c)
    ) +
      geom_line(
        colour = "#E69F52",
        linewidth = 0.4,
        alpha = 0.8,
        na.rm = TRUE
      ) +
      labs(
        title = "Daily Temperature in Timor-Leste",
        x = "Date",
        y = "Temperature (°C)"
      ) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank())
    
  })
  
  output$rain_plot <- renderPlot({
    
    req(nrow(selected_data()) > 0)
    
    ggplot(
      selected_data(),
      aes(x = date, y = rain_mm_day)
    ) +
      geom_line(
        colour = "#38A6C8",
        linewidth = 0.4,
        alpha = 0.8,
        na.rm = TRUE
      ) +
      labs(
        title = "Daily Rainfall in Timor-Leste",
        x = "Date",
        y = "Rainfall (mm/day)"
      ) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank())
    
  })
  
  output$evap_plot <- renderPlot({
    
    req(nrow(selected_data()) > 0)
    
    ggplot(
      selected_data(),
      aes(x = date, y = evap_mm_day)
    ) +
      geom_line(
        colour = "#20A39E",
        linewidth = 0.4,
        alpha = 0.8,
        na.rm = TRUE
      ) +
      labs(
        title = "Daily Evaporation in Timor-Leste",
        x = "Date",
        y = "Evaporation (mm/day)"
      ) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank())
    
  })
  
  # ==========================================================
  # HISTOGRAMS
  # ==========================================================
  
  output$temp_hist <- renderPlot({
    
    ggplot(
      selected_data(),
      aes(x = temp_c)
    ) +
      geom_histogram(
        bins = 30,
        fill = "#E69F52",
        colour = "white",
        na.rm = TRUE
      ) +
      labs(
        x = "Temperature (°C)",
        y = "Frequency"
      ) +
      theme_minimal(base_size = 11)
    
  })
  
  output$rain_hist <- renderPlot({
    
    ggplot(
      selected_data(),
      aes(x = rain_mm_day)
    ) +
      geom_histogram(
        bins = 30,
        fill = "#38A6C8",
        colour = "white",
        na.rm = TRUE
      ) +
      labs(
        x = "Rainfall (mm/day)",
        y = "Frequency"
      ) +
      theme_minimal(base_size = 11)
    
  })
  
  output$evap_hist <- renderPlot({
    
    ggplot(
      selected_data(),
      aes(x = evap_mm_day)
    ) +
      geom_histogram(
        bins = 30,
        fill = "#20A39E",
        colour = "white",
        na.rm = TRUE
      ) +
      labs(
        x = "Evaporation (mm/day)",
        y = "Frequency"
      ) +
      theme_minimal(base_size = 11)
    
  })
  
  # ==========================================================
  # SEASONAL COMPARISON
  # ==========================================================
  
  output$temp_season <- renderPlot({
    
    ggplot(
      selected_data() %>% filter(is.finite(temp_c)),
      aes(x = season, y = temp_c, fill = season)
    ) +
      geom_boxplot(
        alpha = 0.9,
        outlier.alpha = 0.25,
        width = 0.55
      ) +
      scale_fill_manual(
        values = season_colours,
        drop = FALSE
      ) +
      labs(
        title = "Temperature by Season",
        x = NULL,
        y = "Temperature (°C)"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        legend.position = "none",
        axis.text.x = element_text(face = "bold", size = 9),
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
    
  })
  
  output$rain_season <- renderPlot({
    
    ggplot(
      selected_data() %>% filter(is.finite(rain_mm_day)),
      aes(x = season, y = rain_mm_day, fill = season)
    ) +
      geom_boxplot(
        alpha = 0.9,
        outlier.alpha = 0.15,
        width = 0.55
      ) +
      scale_fill_manual(
        values = season_colours,
        drop = FALSE
      ) +
      labs(
        title = "Rainfall by Season",
        x = NULL,
        y = "Rainfall (mm/day)"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        legend.position = "none",
        axis.text.x = element_text(face = "bold", size = 9),
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
    
  })
  
  output$evap_season <- renderPlot({
    
    ggplot(
      selected_data() %>% filter(is.finite(evap_mm_day)),
      aes(x = season, y = evap_mm_day, fill = season)
    ) +
      geom_boxplot(
        alpha = 0.9,
        outlier.alpha = 0.25,
        width = 0.55
      ) +
      scale_fill_manual(
        values = season_colours,
        drop = FALSE
      ) +
      labs(
        title = "Evaporation by Season",
        x = NULL,
        y = "Evaporation (mm/day)"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        legend.position = "none",
        axis.text.x = element_text(face = "bold", size = 9),
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
    
  })
  
  # ==========================================================
  # MLE ENGINE
  # ==========================================================
  
  mle_result <- eventReactive(input$run_mle, {
    
    tryCatch(
      fit_distribution(
        climate_data[[input$variable]],
        input$distribution
      ),
      error = function(e) list(error = conditionMessage(e))
    )
    
  })
  
  output$mle_results <- renderPrint({
    
    r <- mle_result()
    
    if (!is.null(r$error)) {
      cat("Error:", r$error)
      return()
    }
    
    cat("MAXIMUM LIKELIHOOD ESTIMATION RESULTS\n")
    cat("------------------------------------\n")
    
    cat("Variable:", variable_labels[input$variable], "\n")
    cat("Distribution:", input$distribution, "\n")
    cat("Valid sample size:", length(r$x), "\n\n")
    
    cat("MLE Parameter Estimates:\n")
    print(r$estimates)
    
    cat("\nMaximum Log-Likelihood:\n")
    print(r$log_likelihood)
    
    cat("\nConvergence Code (0 = successful):\n")
    print(r$convergence)
    
    if (
      input$distribution != "Normal" &&
      input$variable == "rain_mm_day"
    ) {
      cat(
        "\nNote: Gamma and Weibull use positive rainfall days only. ",
        "Zero-rainfall days are excluded.\n"
      )
    }
    
  })
  
  output$score_results <- renderPrint({
    
    r <- mle_result()
    
    if (!is.null(r$error)) {
      cat("Error:", r$error)
      return()
    }
    
    cat("1. Numerical Score at the MLE:\n")
    print(r$score)
    
    cat("\n2. Score Function Root Approximation:\n")
    print(r$score_root)
    
    cat("\n3. Score Root Magnitude:\n")
    print(r$score_root_norm)
    
    cat("\n4. Root Approximation Parameters:\n")
    print(r$score_root_parameters)
    
    cat("\nInterpretation:\n")
    
    if (r$score_root_norm < 0.01) {
      cat("The score function is sufficiently close to zero.\n")
    } else {
      cat("The score function has not reached a sufficiently small root.\n")
    }
    
  })
  
  output$fisher_results <- renderPrint({
    
    r <- mle_result()
    
    if (!is.null(r$error)) {
      cat("Error:", r$error)
      return()
    }
    
    cat("Observed Fisher Information Matrix:\n")
    print(r$fisher)
    
  })
  
  output$inference_table <- renderTable({
    
    r <- mle_result()
    
    if (!is.null(r$error)) {
      return(data.frame(Message = r$error))
    }
    
    r$inference
    
  }, digits = 5, striped = TRUE, bordered = TRUE)
  
  # ==========================================================
  # LIKELIHOOD SURFACES
  # ==========================================================
  
  surface_result <- eventReactive(input$run_surface, {
    
    tryCatch(
      calculate_surface(
        climate_data[[input$surface_variable]],
        input$surface_distribution
      ),
      error = function(e) list(error = conditionMessage(e))
    )
    
  })
  
  output$likelihood_contour <- renderPlot({
    
    r <- surface_result()
    
    validate(need(is.null(r$error), r$error))
    
    point_data <- data.frame(
      Parameter1 = r$mle1,
      Parameter2 = r$mle2
    )
    
    ggplot(
      r$grid,
      aes(
        x = Parameter1,
        y = Parameter2,
        z = Delta
      )
    ) +
      geom_contour_filled(
        breaks = c(
          0, 2.30, 5.99, 9.21,
          15, 25, 50, 100, 200,
          500, 1000, Inf
        )
      ) +
      geom_point(
        data = point_data,
        aes(x = Parameter1, y = Parameter2),
        inherit.aes = FALSE,
        colour = "#D1495B",
        size = 4,
        shape = 8
      ) +
      labs(
        title = "Log-Likelihood Contour Plot",
        subtitle = "The marked point represents the MLE",
        x = r$result$parameter_names[1],
        y = r$result$parameter_names[2],
        fill = "Likelihood ratio"
      ) +
      theme_minimal(base_size = 12)
    
  })
  
  output$likelihood_3d <- renderPlot({
    
    r <- surface_result()
    
    validate(need(is.null(r$error), r$error))
    
    persp(
      r$axis1,
      r$axis2,
      r$z_matrix,
      theta = 35,
      phi = 25,
      expand = 0.65,
      col = "#8EDAD3",
      border = "#176B70",
      shade = 0.4,
      ticktype = "detailed",
      xlab = r$result$parameter_names[1],
      ylab = r$result$parameter_names[2],
      zlab = "Log-Likelihood",
      main = "3D Log-Likelihood Surface"
    )
    
  })
  
  output$surface_mle <- renderPrint({
    
    r <- surface_result()
    
    if (!is.null(r$error)) {
      cat("Error:", r$error)
      return()
    }
    
    cat("Variable:", variable_labels[input$surface_variable], "\n")
    cat("Distribution:", input$surface_distribution, "\n\n")
    
    cat("MLE Estimates:\n")
    print(r$result$estimates)
    
    cat("\nMaximum Log-Likelihood:\n")
    print(r$result$log_likelihood)
    
  })
  
  # ==========================================================
  # INFERENCE AND DIAGNOSTICS
  # ==========================================================
  
  diagnostic_result <- eventReactive(input$run_diagnostics, {
    
    tryCatch({
      
      f <- fit_distribution(
        climate_data[[input$diag_variable]],
        input$diag_distribution
      )
      
      p <- profile_ci(f)
      
      list(
        fit = f,
        profile = p
      )
      
    }, error = function(e) {
      list(error = conditionMessage(e))
    })
    
  })
  
  # Fitted density
  
  output$density_plot <- renderPlot({
    
    r <- diagnostic_result()
    
    validate(need(is.null(r$error), r$error))
    
    f <- r$fit
    
    ggplot(
      data.frame(Value = f$x),
      aes(x = Value)
    ) +
      geom_histogram(
        aes(y = after_stat(density)),
        bins = 40,
        fill = "#8EDAD3",
        colour = "white"
      ) +
      stat_function(
        fun = function(z) {
          get_density(z, f$estimates, f$distribution)
        },
        colour = "#D1495B",
        linewidth = 1.2
      ) +
      labs(
        title = paste(f$distribution, "Fitted Density"),
        x = variable_labels[input$diag_variable],
        y = "Density"
      ) +
      theme_minimal(base_size = 12)
    
  })
  
  # Q-Q plot
  
  output$qq_plot <- renderPlot({
    
    r <- diagnostic_result()
    
    validate(need(is.null(r$error), r$error))
    
    f <- r$fit
    p <- ppoints(length(f$x))
    
    qq_data <- data.frame(
      Theoretical = get_quantile(
        p,
        f$estimates,
        f$distribution
      ),
      Observed = sort(f$x)
    )
    
    ggplot(
      qq_data,
      aes(x = Theoretical, y = Observed)
    ) +
      geom_point(
        colour = "#176B70",
        alpha = 0.45
      ) +
      geom_abline(
        intercept = 0,
        slope = 1,
        colour = "#D1495B"
      ) +
      labs(
        title = paste(f$distribution, "Q-Q Plot"),
        x = "Theoretical Quantiles",
        y = "Observed Quantiles"
      ) +
      theme_minimal(base_size = 12)
    
  })
  
  # Empirical and fitted CDF
  
  output$cdf_plot <- renderPlot({
    
    r <- diagnostic_result()
    
    validate(need(is.null(r$error), r$error))
    
    f <- r$fit
    x <- sort(f$x)
    
    cdf_data <- data.frame(
      Value = x,
      Empirical = ecdf(x)(x),
      Fitted = get_cdf(
        x,
        f$estimates,
        f$distribution
      )
    )
    
    ggplot(
      cdf_data,
      aes(x = Value)
    ) +
      geom_step(
        aes(y = Empirical, colour = "Empirical CDF"),
        linewidth = 1
      ) +
      geom_line(
        aes(y = Fitted, colour = "Fitted CDF"),
        linewidth = 1
      ) +
      scale_colour_manual(
        values = c(
          "Empirical CDF" = "#176B70",
          "Fitted CDF" = "#D1495B"
        )
      ) +
      labs(
        title = "Empirical CDF vs Fitted CDF",
        x = variable_labels[input$diag_variable],
        y = "Cumulative Probability",
        colour = "CDF Type"
      ) +
      theme_minimal(base_size = 12)
    
  })
  
  # Quantile residual diagnostic
  
  output$residual_plot <- renderPlot({
    
    r <- diagnostic_result()
    
    validate(need(is.null(r$error), r$error))
    
    f <- r$fit
    
    u <- get_cdf(
      f$x,
      f$estimates,
      f$distribution
    )
    
    u <- pmin(
      pmax(u, 1e-10),
      1 - 1e-10
    )
    
    residuals <- qnorm(u)
    
    residual_data <- data.frame(
      Observation = seq_along(residuals),
      Residual = residuals
    )
    
    ggplot(
      residual_data,
      aes(x = Observation, y = Residual)
    ) +
      geom_point(
        colour = "#176B70",
        alpha = 0.4
      ) +
      geom_hline(
        yintercept = 0,
        colour = "#D1495B",
        linetype = "dashed"
      ) +
      geom_hline(
        yintercept = c(-2, 2),
        colour = "#829AB1",
        linetype = "dotted"
      ) +
      labs(
        title = "Quantile Residual Diagnostic",
        x = "Observation Order",
        y = "Standard Normal Quantile Residual"
      ) +
      theme_minimal(base_size = 12)
    
  })
  
  # Wald confidence intervals
  
  output$diag_wald <- renderTable({
    
    r <- diagnostic_result()
    
    if (!is.null(r$error)) {
      return(data.frame(Message = r$error))
    }
    
    r$fit$inference
    
  }, digits = 5)
  
  # Profile likelihood confidence intervals
  
  output$profile_table <- renderTable({
    
    r <- diagnostic_result()
    
    if (!is.null(r$error)) {
      return(data.frame(Message = r$error))
    }
    
    r$profile
    
  }, digits = 5)
  
  # Confidence interval comparison
  
  output$ci_comparison <- renderTable({
    
    r <- diagnostic_result()
    
    if (!is.null(r$error)) {
      return(data.frame(Message = r$error))
    }
    
    w <- r$fit$inference
    p <- r$profile
    
    data.frame(
      Parameter = w$Parameter,
      Wald_Lower = w$Lower_95_CI,
      Wald_Upper = w$Upper_95_CI,
      Profile_Lower = p$Profile_Lower_95_CI,
      Profile_Upper = p$Profile_Upper_95_CI
    )
    
  }, digits = 5)
  
  # Diagnostic summary
  
  output$diagnostic_summary <- renderPrint({
    
    r <- diagnostic_result()
    
    if (!is.null(r$error)) {
      cat("Diagnostic Error:", r$error)
      return()
    }
    
    f <- r$fit
    
    cat("INFERENCE AND DIAGNOSTICS SUMMARY\n")
    cat("---------------------------------\n")
    
    cat("Variable:", variable_labels[input$diag_variable], "\n")
    cat("Distribution:", input$diag_distribution, "\n")
    cat("Valid sample size:", length(f$x), "\n\n")
    
    cat("Maximum Log-Likelihood:\n")
    print(f$log_likelihood)
    
    cat("\nMLE Estimates:\n")
    print(f$estimates)
    
    cat("\nScore at MLE:\n")
    print(f$score)
    
    cat("\nConvergence Code:\n")
    print(f$convergence)
    
    cat(
      "\nExamine the fitted density, Q-Q plot, CDF plot and quantile residual plot ",
      "together to assess model fit.\n"
    )
    
    if (input$diag_distribution != "Normal") {
      cat(
        "\nNote: Gamma and Weibull models use positive observations only. ",
        "Zero values are excluded.\n"
      )
    }
    
    cat(
      "\nDaily climate observations may exhibit temporal dependence. ",
      "The independent-observation likelihood assumption should be considered ",
      "when interpreting the results.\n"
    )
    
    if (
      any(!is.finite(r$profile$Profile_Lower_95_CI)) ||
      any(!is.finite(r$profile$Profile_Upper_95_CI))
    ) {
      cat(
        "\nWarning: One or more profile likelihood endpoints could not be located. ",
        "NA is not a valid confidence bound.\n"
      )
    }
    
  })
  
}

# ============================================================
# 9. RUN SHINY APPLICATION
# ============================================================

shinyApp(
  ui = ui,
  server = server
)

