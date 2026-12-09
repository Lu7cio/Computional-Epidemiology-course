# SEIR-D model with lockdowns: single, periodic (intervals) and case-triggered
library(deSolve)
library(ggplot2)
library(ggtext)     # light blue box below the plot
library(patchwork)  # panel plot of all scenarios

# Set parameters
k <- 1/5.5   # Incubation rate: 0.182 per day
zeta <- 1/7  # Rate of leaving the infectious state (recovery or death): 0.143 per day
IFR <- 0.004 # Infection fatality ratio
mu <- zeta * IFR           # Death rate ≈ 5.7e-4 per day
landa <- zeta * (1 - IFR)  # Recovery rate ≈ 0.142 per day
base_contact_rate <- 10   # NOTE: R0 = 0.35 with these values, no epidemic; try 5
base_transmission_probability_contact <- 0.1
beta <- base_contact_rate * base_transmission_probability_contact

N <- 10e6                        # population: 10 million people
lockdown_contact_factor <- 0.1  # contacts during lockdown = 30 % of normal
lockdown_duration <- 30         # days, for single lockdowns

# Set lockdown conditions
lockdown_after_30days    <- list(type = "single", start = 30,  duration = lockdown_duration)
lockdown_after_180days   <- list(type = "single", start = 180, duration = lockdown_duration)
interval_lockdown_15Days <- list(type = "interval", period = 15)
interval_lockdown_30Days <- list(type = "interval", period = 30)
threshold_lockdown_1     <- list(type = "threshold", threshold = 0.001)
threshold_lockdown_2     <- list(type = "threshold", threshold = 0.1)
no_lockdown              <- list(type = "none")

lockdown_active <- function(policy, t, I) {
  switch(policy$type,
         none      = FALSE,
         single    = t >= policy$start && t < policy$start + policy$duration,
         interval  = (floor(t / policy$period) %% 2) == 0,
         threshold = I > policy$threshold)
}

seird <- function(t, y, parms) {
  with(as.list(y), {
    in_lockdown <- lockdown_active(parms$policy, t, I / N)
    contact_rate <- base_contact_rate * if (in_lockdown) lockdown_contact_factor else 1
    beta_t <- contact_rate * base_transmission_probability_contact
    dS <- -beta_t * S * I / N
    dE <-  beta_t * S * I / N - k * E
    dI <-  k * E - (landa + mu) * I
    dR <-  landa * I
    dD <-  mu * I
    list(c(dS, dE, dI, dR, dD), lockdown = as.numeric(in_lockdown))
  })
}

# Initial state: 0.1 % of the population infectious (10,000 people)
I0 <- 0.00001 * N
y0 <- c(S = N - I0, E = 0, I = I0, R = 0, D = 0)

run_scenario <- function(policy) {
  # Fixed-step RK4 (0.1 day) copes with the lockdown switching on and off;
  # keep one row per day for plotting
  fine_times <- seq(0, 365, by = 0.1)
  out <- as.data.frame(ode(y0, fine_times, seird, parms = list(policy = policy), method = "rk4"))
  out <- out[abs(out$time - round(out$time)) < 1e-9, ]
  out$time <- round(out$time)
  comps <- c("S", "E", "I", "R", "D")
  states <- data.frame(time = rep(out$time, length(comps)),
                       compartment = factor(rep(comps, each = nrow(out)), levels = comps),
                       value = unlist(out[comps], use.names = FALSE))
  
  # Lockdown periods as start/end intervals (one red area per period)
  runs <- rle(out$lockdown == 1)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1
  lockdowns <- data.frame(xmin = out$time[starts[runs$values]],
                          xmax = out$time[pmin(ends[runs$values] + 1, nrow(out))])
  
  # Summary numbers at the end of the simulation
  last <- out[nrow(out), ]
  summary <- list(total_exposed = N - I0 - last$S,             # everyone who got infected (S -> E) during the 365 days
                  total_infected = last$I + last$R + last$D,   # everyone who became infectious (incl. the 10,000 at the start)
                  deaths = last$D,
                  recovered = last$R,
                  peak_I = max(out$I),
                  peak_day = out$time[which.max(out$I)],
                  peak_E = max(out$E),
                  peak_E_day = out$time[which.max(out$E)],
                  lockdown_days = sum(out$lockdown[-nrow(out)]))
  list(states = states, lockdowns = lockdowns, summary = summary)
}

scenarios <- list("No lockdown" = no_lockdown,
                  "Lockdown after 30 days" = lockdown_after_30days,
                  "Lockdown after 180 days" = lockdown_after_180days,
                  "Interval lockdown 15 days" = interval_lockdown_15Days,
                  "Interval lockdown 30 days" = interval_lockdown_30Days,
                  "Threshold lockdown (I > 0.1 %)" = threshold_lockdown_1,
                  "Threshold lockdown (I > 1 %)" = threshold_lockdown_2)

# Number of people with its share of the population, e.g. "9,238,000 (92.38 %)"
num <- function(x) sprintf("%s (%.2f %%)", format(round(x), big.mark = ",", scientific = FALSE), 100 * x / N)

# Folder for the PNG files (created if missing)
plot_dir <- "/Users/mariokummer/Desktop/Computional-Epidemiology-course/plots"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# One plot per scenario; the numbers sit in a small light blue box below it.
# base_size and box_size let the panel plot use smaller text.
make_plot <- function(name, out_df, base_size = 20, box_size = 11) {
  s <- out_df$summary
  label <- paste0("**Total exposed:** ", num(s$total_exposed),
                  " &nbsp;|&nbsp; **Total infected:** ", num(s$total_infected),
                  " &nbsp;|&nbsp; **Recovered:** ", num(s$recovered),
                  " &nbsp;|&nbsp; **Deaths:** ", num(s$deaths), "<br>",
                  "**Peak infectious:** ", num(s$peak_I), " (day ", s$peak_day, ")",
                  " &nbsp;|&nbsp; **Peak exposed:** ", num(s$peak_E), " (day ", s$peak_E_day, ")",
                  " &nbsp;|&nbsp; **Lockdown days:** ", s$lockdown_days)
  
  ggplot(out_df$states, aes(x = time, y = value)) +
    geom_rect(data = out_df$lockdowns,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "red", alpha = 0.15) +
    geom_line(aes(color = compartment)) +
    annotate("point", x = s$peak_day, y = s$peak_I, size = base_size / 7) +          # peak I (dot)
    annotate("point", x = s$peak_E_day, y = s$peak_E, size = base_size / 7, shape = 17) + # peak E (triangle)
    scale_color_brewer(palette = "Dark2") +
    scale_y_continuous(labels = scales::label_comma()) +
    labs(x = "time (days)", y = "number of people", title = name, caption = label) +
    theme(legend.position = "bottom", legend.title = element_blank(),
          text = element_text(size = base_size),
          plot.caption.position = "plot",
          plot.caption = element_textbox_simple(
            size = box_size, lineheight = 1.3, halign = 0.5,
            fill = "#DCEBF7", box.colour = "#9DC3E6", linewidth = 0.4, r = unit(4, "pt"),
            padding = margin(4, 6, 4, 6), margin = margin(t = 8)))
}

results <- list()

for (name in names(scenarios)) {
  out_df <- run_scenario(scenarios[[name]])
  results[[name]] <- out_df
  
  p <- make_plot(name, out_df)
  print(p)
  ggsave(file.path(plot_dir, paste0(gsub("[^A-Za-z0-9]+", "_", name), ".png")),
         p, width = 10, height = 7)
}

# ---------------------------------------------------------------------------
# Panel plot: all scenarios in one figure, each with its own small blue box
# ---------------------------------------------------------------------------
panel_plots <- lapply(names(results), function(name)
  make_plot(name, results[[name]], base_size = 11, box_size = 7.5))

panel <- wrap_plots(panel_plots, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(title = sprintf("SEIR-D with lockdowns, %s people, 365 days",
                                  format(N, big.mark = ",", scientific = FALSE)),
                  theme = theme(plot.title = element_text(size = 16))) &
  theme(legend.position = "top")   # shared legend at the top, so every box stays right under its plot

print(panel)
ggsave(file.path(plot_dir, "all_scenarios.png"), panel, width = 14, height = 18)
