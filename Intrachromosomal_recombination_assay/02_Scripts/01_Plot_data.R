# info --------------------------------------------------------------------
# purpose: plot recombination assay survival data
# author: Robert Gnuegge (robert.gnuegge@gmail.com)
# created: 10/04/26
# last modified: 10/24/26

# read helper functions and files -----------------------------------------
source(file = "../Src/JFly_colors.R")
source(file = "../Src/Misc_helper_functions.R")

library(car)

# read and process data ----------------------------------------------------
raw_data <- read.table(file = "01_Raw_data/Survival_data.txt", header = TRUE)
raw_data$survival <- raw_data$YPGal_cfu / raw_data$YPD_cfu * 100

survival_mean <- aggregate(survival ~ Strain, data = raw_data, FUN = mean)
survival_sd <- aggregate(survival ~ Strain, data = raw_data, FUN = sd)

# plotting -----------------------------------------------------------------
MyColors <- c("gray", JFly_colors[2])
y_range <- c(0, 90)

# print to PDF
pdf(file = "tmp.pdf", width = 1.33, height = 3.25)
par(cex = 1, mar = c(5.1, 4.1, 4.1, 2.1) - c(-1.1, 0.9, 2.7, 2.1), tcl = -0.3, mgp = c(2.25, 0.6, 0), las = 1)

# plot barplot
bp <- barplot(height = survival_mean$survival, beside = TRUE, ylim = y_range, xlab = NA, ylab = "Survival (%)", col = MyColors)

# bar labels
LabelTxt <- c(expression(italic("exo1")*Delta~italic("sgs1")*Delta),
              expression(italic("exo1")*Delta~italic("sgs1")*Delta~italic("fun30")*Delta))

text(x = bp[, 1], y = par("usr")[3] - 4, labels = LabelTxt, srt = 45, xpd = TRUE, adj = c(1, 0.5))


# add individual data.points
x <- as.vector(t(bp))
x_shift <- min(diff(sort(x))) / 12

tmp <- raw_data$survival[raw_data$Strain == "exo1 sgs1"]
for(n in 1:length(tmp)){
  points(x = x[1] + (n - 4) * x_shift, y = tmp[n], pch = 20, cex = 0.67, col = gray(level = 0.4))
}

tmp <- raw_data$survival[raw_data$Strain == "exo1 sgs1 fun30"]
for(n in 1:length(tmp)){
  points(x = x[2] + (n - 4) * x_shift, y = tmp[n], pch = 20, cex = 0.67, col = gray(level = 0.4))
}

# add error bars (sd)
arrows(x0 = x,
       y0 = survival_mean$survival - survival_sd$survival,
       x1 = x,
       y1 = survival_mean$survival + survival_sd$survival,
       length = 0.03, # length of arrow head
       angle = 90, # angle of arrow head
       code = 3 # to draw arrow head on both ends
)


# are the date normally distributed?
shapiro.test(x = raw_data$survival[raw_data$Strain == "exo1 sgs1"])  # p = 0.3313
shapiro.test(x = raw_data$survival[raw_data$Strain == "exo1 sgs1 fun30"])  # p = 0.1041

# are the variances of the two groups homogeneous?
leveneTest(survival ~ Strain, data = raw_data) # p = 0.93

# add p-value
test_results <- t.test(x = raw_data$survival[raw_data$Strain == "exo1 sgs1"], y = raw_data$survival[raw_data$Strain == "exo1 sgs1 fun30"], var.equal = TRUE)
y <- 93
segments(x0 = x[1], y0 = y, x1 = x[2], y1 = y, xpd = TRUE)
text(x = mean(x), y = y, labels = paste0("p = ", round(x = test_results$p.value, digits = 4), "   "), pos = 3, offset = 0.4, xpd = TRUE)

dev.off()
GS_embed_fonts(input = "tmp.pdf", output = "04_Plots/ade2_recombination_assay.pdf")