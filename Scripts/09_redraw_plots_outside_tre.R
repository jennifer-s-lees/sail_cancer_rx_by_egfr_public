library(ggpubr)

## SPLINES of any treatment by egfr ----
## Figure 1
# female vs. male plot

pred_logmod <- read_csv("Outputs/pred_logmod.csv") %>% 
  filter(cancer_type != "Breast" & cancer_type != "Prostate") |>
  mutate(cancer_type = FctCancerType(cancer_type))

female_vs_male_logplot <- ggplot(pred_logmod, aes(x = egfr, y = estimate, color = sex_name)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = sex_name), alpha = 0.2, colour = NA) +
  geom_vline(xintercept = c(30), linetype = "dotted") +
  geom_vline(xintercept = c(60), linetype = "dashed") +
  geom_vline(xintercept = c(90), linetype = "solid") +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 120, 150)) +
  scale_colour_manual(values = c("hotpink", "royalblue")) +
  scale_fill_manual(values = c("hotpink", "royalblue")) +
  ylim(c(0, 1)) +
  facet_wrap(~cancer_type, nrow = 1) +
  labs(x = "eGFR (mL/min/1.73m2)", y = "Adjusted probability", title = "Female vs. Male", fill = "", color = "") +
  theme_bw()
female_vs_male_logplot

ggsave("Outputs/Figure1.pdf",
       plot = female_vs_male_logplot,
       device = "pdf",
       height = 4, width = 16, units = "in")


## Figure 2

pred_logmod_m <- read_csv("Outputs/pred_logmod_m.csv") %>% 
  mutate(cancer_type = FctCancerType(cancer_type))
pred_logmod_f <- read_csv("Outputs/pred_logmod_f.csv") %>% 
  mutate(cancer_type = FctCancerType(cancer_type))

# male
male_logplot <- ggplot(pred_logmod_m, aes(x = egfr, y = estimate, color = group)) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group), alpha = 0.2, colour = NA) +
  geom_vline(xintercept = c(30), linetype = "dotted") +
  geom_vline(xintercept = c(60), linetype = "dashed") +
  geom_vline(xintercept = c(90), linetype = "solid") +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 120, 150)) +
  scale_colour_manual(values = "royalblue") +
  scale_fill_manual(values = "royalblue") +
  ylim(c(0, 1)) +
  facet_wrap(~cancer_type, nrow = 1) +
  labs(x = "eGFR (mL/min/1.73m2)", y = "Adjusted probability", title = "Male", color = "", fill = "") +
  theme_bw()
male_logplot

# female
female_logplot <- ggplot(pred_logmod_f, aes(x = egfr, y = estimate, color = group)) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group), alpha = 0.2, colour = NA) +
  geom_vline(xintercept = c(30), linetype = "dotted") +
  geom_vline(xintercept = c(60), linetype = "dashed") +
  geom_vline(xintercept = c(90), linetype = "solid") +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 120, 150)) +
  scale_colour_manual(values = "hotpink") +
  scale_fill_manual(values = "hotpink") +
  ylim(c(0, 1)) +
  facet_wrap(~cancer_type, nrow = 1) +
  labs(x = "eGFR (mL/min/1.73m2)", y = "Adjusted probability", title = "Female", colour = "", fill = "") +
  theme_bw()
female_logplot

comb_logplot <- ggarrange(male_logplot, female_logplot,
                          nrow = 2, 
                          common.legend = TRUE)
comb_logplot 

ggsave("Outputs/Figure2.pdf",
       plot = comb_logplot,
       device = "pdf",
       height = 8, width = 16, units = "in")


## SPLINES of treatment type by egfr ----

pred_long_m <- read_csv("Outputs/pred_long_m.csv") %>% 
  mutate(tx_smry = FctTreatmentSmry(group),
         cancer_type = FctCancerType(cancer_type))
pred_long_f <- read_csv("Outputs/pred_long_f.csv") %>% 
  mutate(tx_smry = FctTreatmentSmry(group),
         cancer_type = FctCancerType(cancer_type))

# male
male_plot <- ggplot(pred_long_m, aes(x = egfr, y = estimate, color = tx_smry)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = tx_smry), alpha = 0.2, colour = NA) +
  geom_vline(xintercept = c(30), linetype = "dotted") +
  geom_vline(xintercept = c(60), linetype = "dashed") +
  geom_vline(xintercept = c(90), linetype = "solid") +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 120, 150)) +
  scale_colour_brewer(palette = "Spectral") +
  #scale_colour_manual(values = BlueSpectrum) + 
  #scale_fill_manual(values = BlueSpectrum) +
  ylim(c(0, 1)) +
  facet_wrap(~cancer_type, nrow = 1) +
  labs(x = "eGFR (mL/min/1.73m2)", y = "Adjusted probability", title = "Male", color = "", fill = "") +
  theme_bw()

# female
female_plot <- ggplot(pred_long_f, aes(x = egfr, y = estimate, color = tx_smry)) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = tx_smry), alpha = 0.2, colour = NA) +
  geom_vline(xintercept = c(30), linetype = "dotted") +
  geom_vline(xintercept = c(60), linetype = "dashed") +
  geom_vline(xintercept = c(90), linetype = "solid") +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 120, 150)) +
  scale_colour_brewer(palette = "Spectral") +
  #scale_colour_manual(values = PinkSpectrum) + 
  #scale_fill_manual(values = PinkSpectrum) +
  ylim(c(0, 1)) +
  facet_wrap(~cancer_type, nrow = 1) +
  labs(x = "eGFR (mL/min/1.73m2)", y = "Adjusted probability", title = "Female", color = "", fill = "") + 
  theme_bw()

comb_plot <- ggarrange(male_plot, female_plot,
                       nrow = 2, 
                       common.legend = TRUE)
comb_plot 

ggsave("Outputs/Figure3.pdf",
       plot = comb_plot,
       device = "pdf",
       height = 8, width = 16, units = "in")

## SPLINES of 1 year survival by egfr ----

pred_logmod_m_surv1y <- read_csv("Outputs/pred_logmod_m_surv1y.csv") %>% 
  mutate(tx_smry = FctTreatmentSmry(group),
         cancer_type = FctCancerType(cancer_type), 
         sex_name = "Male")
pred_logmod_f_surv1y <- read_csv("Outputs/pred_logmod_f_surv1y.csv") %>% 
  mutate(tx_smry = FctTreatmentSmry(group),
         cancer_type = FctCancerType(cancer_type), 
         sex_name = "Female")

# male
male_plot_surv1y <- ggplot(pred_logmod_m_surv1y, aes(x = egfr, y = estimate)) +
  geom_line(size = 1.2, colour = "royalblue") +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "royalblue") +
  geom_vline(xintercept = c(30), linetype = "dotted") +
  geom_vline(xintercept = c(60), linetype = "dashed") +
  geom_vline(xintercept = c(90), linetype = "solid") +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 120, 150)) +
  ylim(c(0, 1)) +
  facet_wrap(~cancer_type, nrow = 1) +
  labs(x = "eGFR (mL/min/1.73m2)", y = "Adjusted probability", title = "Male") +
  theme_bw()

# female
female_plot_surv1y <- ggplot(pred_logmod_f_surv1y, aes(x = egfr, y = estimate)) +
  geom_line(size = 1.2, colour = "hotpink") +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "hotpink") +
  geom_vline(xintercept = c(30), linetype = "dotted") +
  geom_vline(xintercept = c(60), linetype = "dashed") +
  geom_vline(xintercept = c(90), linetype = "solid") +
  scale_x_continuous(breaks = c(0, 30, 60, 90, 120, 150)) +
  ylim(c(0, 1)) +
  facet_wrap(~cancer_type, nrow = 1) +
  labs(x = "eGFR (mL/min/1.73m2)", y = "Adjusted probability", title = "Female") +
  theme_bw()

comb_plot_surv1y <- ggarrange(male_plot_surv1y, female_plot_surv1y,
                              nrow = 2, 
                              common.legend = TRUE)
comb_plot_surv1y 


ggsave("Outputs/Figure4.pdf",
       plot = comb_plot_surv1y,
       device = "pdf",
       height = 8, width = 16, units = "in")
