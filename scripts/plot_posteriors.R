load('posteriors.RData')

for (i in seq(1, 7)) {
    histname <- print(paste0("results/beta_hist", i, ".png"))
    linename <- print(paste0("results/beta_trace", i, ".png"))
    png(histname, width = 700, height = 450)
    plot(hist(post$beta[,i], breaks=25))

    png(linename)
    plot(post$beta[,i], type='l')
}

png('results/phi_hist.png', width = 700, height = 450)
plot(hist(post$phi, breaks=25))

png('results/theta_hist.png', width = 700, height = 450)
plot(hist(post$theta, breaks=25))

png('results/sigma_hist.png', width = 700, height = 450)
plot(hist(post$sigma, breaks=25))

png('results/phi_trace.png', width = 700, height = 450)
plot(post$phi, type='l')

png('results/theta_trace.png', width = 700, height = 450)
plot(post$theta, type='l')

png('results/sigma_trace.png', width = 700, height = 450)
plot(post$sigma, type='l')
