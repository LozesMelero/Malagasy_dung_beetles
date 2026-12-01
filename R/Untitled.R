library(deeptime)
library(ggplot2)
library(tidyverse)

## Geological intervals with ICS colours and custom abbreviations ---------------
geo_epochs <- data.frame(
  name    = c("Eocene", "Oligocene", "Miocene", "Pliocene", "Pleistocene"),
  max_age = c(56,       33.9,        23.03,     5.333,      2.58),
  min_age = c(33.9,     23.03,       5.333,     2.58,       0),
  color   = c("#FDB46C", "#FDC07A", "#FFFF00", "#FFFF99", "#FFF2AE"),
  abbr    = c("Eocene", "Oligocene", "Miocene", "Plio.", "Pleist.")
)
geo_periods <- data.frame(
  name    = c("Paleogene", "Neogene", "Quaternary"),
  max_age = c(66,          23.03,     2.58),
  min_age = c(23.03,       2.58,      0),
  color   = c("#FD9A52", "#FFE619", "#F9F97F"),
  abbr    = c("Paleogene", "Neogene", "Quat.")
)

## Alternating grey / white background bands (one per epoch) -------------------
bg_fill <- ifelse(seq_len(nrow(geo_epochs)) %% 2 == 1, "grey90", "white")

## Trait through time: mean on the original scale (g) ---------------------------
tt <- summarize.times(Lemurs_contsimmap, traits = "trait_1",
                      res = 100, FUN = "median")

## Convert to long format (age = Ma before present) -----------------------------
ts <- attr(tt, "ts")
m  <- matrix(as.numeric(tt), nrow = nrow(tt), ncol = ncol(tt))
colnames(m) <- paste0("sim", seq_len(ncol(m)))

df <- as.data.frame(m) %>%
  mutate(age = max(ts) - ts) %>%
  pivot_longer(-age, names_to = "sim", values_to = "value")

## Summary across simulations: mean trajectory and 95% interval -----------------
smry <- df %>%
  group_by(age) %>%
  summarise(avg = mean(value, na.rm = TRUE),
            lo  = quantile(value, 0.025, na.rm = TRUE),
            hi  = quantile(value, 0.975, na.rm = TRUE),
            .groups = "drop")

xmax <- max(df$age)
yr   <- range(df$value, na.rm = TRUE)
ylim <- c(yr[1], yr[2] + 0.03 * diff(yr))

## Plot -------------------------------------------------------------------------
p <- ggplot() +
  # Alternating grey / white background bands
  annotate("rect", xmin = geo_epochs$min_age, xmax = geo_epochs$max_age,
           ymin = -Inf, ymax = Inf, fill = bg_fill) +
  # All simulated trajectories
  geom_line(data = df, aes(x = age, y = value, group = sim),
            colour = "grey30", alpha = 0.05, linewidth = 0.2) +
  # 95% interval (dashed) and mean across simulations (solid)
  geom_line(data = smry, aes(x = age, y = lo), colour = "firebrick",
            linetype = "dashed", linewidth = 0.8) +
  geom_line(data = smry, aes(x = age, y = hi), colour = "firebrick",
            linetype = "dashed", linewidth = 0.8) +
  geom_line(data = smry, aes(x = age, y = avg), colour = "firebrick",
            linewidth = 1.3) +
  scale_x_reverse(breaks = seq(0, 40, 5)) +
  # Geological scales under the plot (ICS colours): epochs and periods
  coord_geo(xlim = c(xmax, 0), ylim = ylim,
            pos = list("bottom", "bottom"),
            dat = list(geo_epochs, geo_periods),
            abbrv = TRUE,                 # use the custom 'abbr' column
            skip = "",                    # do not hide any label
            size = "auto",                # shrink text to fit each interval
            center_end_labels = TRUE,     # centre labels of cut intervals
            height = list(unit(1.2, "line"), unit(1.2, "line"))) +
  labs(x = "Time (Ma)", y = "Log median body mass (g)") +
  theme_classic(base_size = 14) +
  theme(axis.line = element_blank())      # remove black axis lines

p

ggsave("Figures/Log_Lemurs_median_bodymass_through_time.pdf", p,
       height = 120, width = 180, units = "mm")

