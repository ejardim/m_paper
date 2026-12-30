#==================================================================
# script for M analysis
# EJ
# 20251027
#==================================================================


#------------------------------------------------------------------
# load & set up
#------------------------------------------------------------------

library(FLa4a)
library(FLBRP)
library(ggplotFL)
library(reshape2)
library(knitr)
library(parallel)
# stock
nep.stk <- readRDS("NEP_6_STK.RDS")
ages  <- as.numeric(dimnames(m(nep.stk))$age)
years <- as.numeric(dimnames(m(nep.stk))$year)
rng <- range(nep.stk)
# weights at age
wa <- yearMeans(stock.wt(nep.stk))
# index
nep.idx <- readRDS("NEP_6_IDX.RDS")

# number of cores
cores <- 5

panel_labels <- c("c" = "Current", "t" = "Then", "l" = "Lorenz", "b" = "Brodziak", "om" = "Operating Model", "Rec" = "Recruitment", "SB" = "Spawning Stock Biomass", "C" = "Catches", "F" = "Fishing mortality")


#------------------------------------------------------------------
# growth model and parameters
#------------------------------------------------------------------

t0 <- 0
k <- 0.126
linf <- 86.1
a <- 0.000481
b <- 3.075
lmin <- 9 # from MEDITS data
l50 <- 25.3 # Vigo et al. 2024 (from STECF EWG 25-09, please check)
maxage <- t0 + 3/k

#VBGF function Bertalanffy Growth Function (VBGF):
nep6.vb <- a4aGr(
  grMod=~linf*(1-exp(-k*(t-t0))),
  grInvMod=~t0-1/k*log(1-len/linf),
  params=FLPar(linf=linf, k=k, t0=t0, units=c("cm","year-1","year"))
)

#------------------------------------------------------------------
# M models
#------------------------------------------------------------------

# current model - For NEP 6 is Chen and Watanabe (STECF EWG 25-06)
m.c <- m(nep.stk)

# age-dependent version of the Chen & Watanabe model, Chen, S., & Watanabe, S. (1989)
# mChen_sim <- FLModelSim(model=~k / (1 - exp(-k * (age - t0))),
#   params=FLPar(k=k, t0 = t0))
# m.cw <- m.c
# m.cw[] <- predict(mChen_sim, age=ages+0.5)

# constant M, Then, A. Y., Hoenig, J. M., Hall, N. G., & Hewitt, D. A. (2015)
mThen_sim <- FLModelSim(model=~4.899 * max_age^(-0.916),
  params=FLPar(max_age=maxage))
a4aM_Then <- a4aM(level = mThen_sim)
range(a4aM_Then, c("min","max")) <- rng[c("min", "max")]
range(a4aM_Then, c("minyear","maxyear")) <- rng[c("minyear", "maxyear")]
m.t <- m(a4aM_Then)

# weight based Lorenz
mLoz_sim <- FLModelSim(model=~3*wt^(-0.288))
m.l <- m.c
# m.l[] <- predict(mLoz_sim, wt=wa*1000) # THIS GIVES AN ERROR
m.l[] <- 3*(wa*1000)^(-0.288)

# length based Brodziak Brodziak, J., Ianelli, J., Lorenzen, K., & Method, R. D. (2011)
mBrod_sim <- FLModelSim(model=~k*l50/len, params=FLPar(l50=l50, k=k))
mBrod <- FLQuant(dimnames=list(len=lmin:linf, year=rng["minyear"]:rng["maxyear"]))
mBrod[] <- predict(mBrod_sim, len=lmin:linf+0.5)
mBrod <- l2a(mBrod, nep6.vb, stat="mean")
m.b <- mBrod[ac(ages)]

# plot
df0 <- FLQuants(list(Brodziak=m.b, Current=m.c, Lorenz=m.l, Then=m.t))
df0 <- lapply(df0, "[", j=1)
df0 <- do.call(cbind, df0)
df0 <- melt(df0, c("age", "model"))
df0$age <- df0$age-0.5
png("mmodels_NEP6.png", 800, 800)
xyplot(value ~ age, groups = model, data = df0, type = "b",
  ylab = "M", auto.key = list(space = "top", columns = 5),
  par.settings = list(
    superpose.symbol = list(pch = 19),
    superpose.line = list(lwd = 2)
  )
)
dev.off()

#------------------------------------------------------------------
# Set up a4a stock assessment model
# the fmodel was set based on tests of convergence
#------------------------------------------------------------------

fmod <- ~  s(age, k = 6)  + s(year, k = 8) + ti(age, year, k = c(6, 8))
qmod <- list(~factor(replace(age, age > 4, 4)))
srmod <- ~s(year, k = 4)
## mcmc set up
# random seed
rs <- 123
# number of iters
it <- 250

#------------------------------------------------------------------
# OM = current #------------------------------------------------------------------

## Operating model
om.c <- nep.stk
fit <- simulate(sca(om.c, nep.idx, fmodel=fmod, qmodel=qmod, srmodel = srmod), it, seed=rs, obserror=TRUE)

# update stock
om.c <- om.c+fit

## OEM
stk.oem <- om.c
idx.oem <- nep.idx[[1]]
index(idx.oem) <- index(fit)[[1]]
idx.oem <- FLIndices(idx=idx.oem)

## MP

### current
stk.c <- stk.oem
m(stk.c)[] <- m.c

### chen watanabe
# stk.cw <- stk.oem
# m(stk.cw)[] <- m.cw

### Then
stk.t <- stk.oem
m(stk.t)[] <- m.t

### Lorenz
stk.l <- stk.oem
m(stk.l)[] <- m.l

### Brodziak
stk.b <- stk.oem
m(stk.b)[] <- m.b

### call sca in parallel
stks <- FLStocks(c=stk.c, t=stk.t, l=stk.l, b=stk.b)
idxs <- list(c=idx.oem, t=idx.oem, l=idx.oem, b=idx.oem)
fits <- scas(stks, idxs, fmodel=list(fmod), qmodel=list(qmod), srmodel=list(srmod), workers=cores)

### output (add om)
output.c <- stks + fits
output.c <- FLStocks(c(output.c, FLStocks(om=om.c)))

### plot
png("om_c.png", 1000, 1000)
plot(output.c, probs=c(0.9,0.9,0.5,0.1,0.1)) +
  facet_grid(qname ~ stock, scales = "free_y", labeller = as_labeller(panel_labels)) +
  labs(title = "OM: current") +
  theme(legend.position = "none", plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold")) +
  scale_colour_manual(values = rep("grey40", 6)) +
  scale_fill_manual(values = rep("grey60", 6))
dev.off()

#------------------------------------------------------------------
# OM = then
#------------------------------------------------------------------

## Operating model
om.t <- nep.stk
m(om.t)[] <- m.t
fit <- simulate(sca(om.t, nep.idx, fmodel=fmod, qmodel=qmod, srmodel = srmod), it, seed=rs, obserror=TRUE)

om.t <- om.t+fit

## OEM
stk.oem <- om.t
idx.oem <- nep.idx[[1]]
index(idx.oem) <- index(fit)[[1]]
idx.oem <- FLIndices(idx=idx.oem)

## MP

### current
stk.c <- stk.oem
m(stk.c)[] <- m.c

### chen watanabe
# stk.cw <- stk.oem
# m(stk.cw)[] <- m.cw

### Then
stk.t <- stk.oem
m(stk.t)[] <- m.t

### Lorenz
stk.l <- stk.oem
m(stk.l)[] <- m.l

### Brodziak
stk.b <- stk.oem
m(stk.b)[] <- m.b

### call sca in parallel
stks <- FLStocks(c=stk.c, t=stk.t, l=stk.l, b=stk.b)
idxs <- list(c=idx.oem, t=idx.oem, l=idx.oem, b=idx.oem)
fits <- scas(stks, idxs, fmodel=list(fmod), qmodel=list(qmod), srmodel=list(srmod), workers=cores)

### output
output.t <- stks + fits
output.t <- FLStocks(c(output.t, FLStocks(om=om.t)))

### plot
png("om_t.png", 1000, 1000)
plot(output.t, probs=c(0.9,0.9,0.5,0.1,0.1)) +
  facet_grid(qname ~ stock, scales = "free_y", labeller = as_labeller(panel_labels)) +
  labs(title = "OM: Then") +
  theme(legend.position = "none", plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold")) +
  scale_colour_manual(values = rep("grey40", 6)) +
  scale_fill_manual(values = rep("grey60", 6))
dev.off()

#------------------------------------------------------------------
# OM = lorenz #------------------------------------------------------------------

## Operating model
om.l <- nep.stk
m(om.l)[] <- m.l
fit <- simulate(sca(om.l, nep.idx, fmodel=fmod, qmodel=qmod, srmodel = srmod), it, seed=rs, obserror=TRUE)

om.l <- om.l+fit

## OEM
stk.oem <- om.l
idx.oem <- nep.idx[[1]]
index(idx.oem) <- index(fit)[[1]]
idx.oem <- FLIndices(idx=idx.oem)

## MP

### current
stk.c <- stk.oem
m(stk.c)[] <- m.c

# ### chen watanabe
# stk.cw <- stk.oem
# m(stk.cw)[] <- m.cw

### Then
stk.t <- stk.oem
m(stk.t)[] <- m.t

### Lorenz
stk.l <- stk.oem
m(stk.l)[] <- m.l

### Brodziak
stk.b <- stk.oem
m(stk.b)[] <- m.b

### call sca in parallel
stks <- FLStocks(c=stk.c, t=stk.t, l=stk.l, b=stk.b)
idxs <- list(c=idx.oem, t=idx.oem, l=idx.oem, b=idx.oem)
fits <- scas(stks, idxs, fmodel=list(fmod), qmodel=list(qmod), srmodel = list(srmod), workers=cores)

### output
output.l <- stks + fits
output.l <- FLStocks(c(output.l, FLStocks(om=om.l)))

### plot
png("om_l.png", 1000, 1000)
plot(output.l, probs=c(0.9,0.9,0.5,0.1,0.1)) +
  facet_grid(qname ~ stock, scales = "free_y", labeller = as_labeller(panel_labels)) +
  labs(title = "OM: Lorenz") +
  theme(legend.position = "none", plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold")) +
  scale_colour_manual(values = rep("grey40", 6)) +
  scale_fill_manual(values = rep("grey60", 6))
dev.off()

#------------------------------------------------------------------
# OM = brodziak #------------------------------------------------------------------

## Operating model
om.b <- nep.stk
m(om.b)[] <- m.b
fit <- simulate(sca(om.b, nep.idx, fmodel=fmod, qmodel=qmod, srmodel=srmod), it, seed=rs, obserror=TRUE)

om.b <- om.b+fit

## OEM
stk.oem <- om.b
idx.oem <- nep.idx[[1]]
index(idx.oem) <- index(fit)[[1]]
idx.oem <- FLIndices(idx=idx.oem)

## MP

### current
stk.c <- stk.oem
m(stk.c)[] <- m.c

# ### chen watanabe
# stk.cw <- stk.oem
# m(stk.cw)[] <- m.cw

### Then
stk.t <- stk.oem
m(stk.t)[] <- m.t

### Lorenz
stk.l <- stk.oem
m(stk.l)[] <- m.l

### Brodziak
stk.b <- stk.oem
m(stk.b)[] <- m.b

### call sca in parallel
stks <- FLStocks(c=stk.c, t=stk.t, l=stk.l, b=stk.b)
idxs <- list(c=idx.oem, t=idx.oem, l=idx.oem, b=idx.oem)
fits <- scas(stks, idxs, fmodel=list(fmod), qmodel=list(qmod), srmodel = list(srmod), workers=cores)

### output
output.b <- stks + fits
output.b <- FLStocks(c(output.b, FLStocks(om=om.b)))

### plot
png("om_b.png", 1000, 1000)
plot(output.b, probs=c(0.9,0.9,0.5,0.1,0.1)) +
  facet_grid(qname ~ stock, scales = "free_y", labeller = as_labeller(panel_labels)) +
  labs(title = "OM: Brodziak") +
  theme(legend.position = "none", plot.title.position = "plot", plot.title = element_text(hjust = 0.5, face = "bold")) +
  scale_colour_manual(values = rep("grey40", 6)) +
  scale_fill_manual(values = rep("grey60", 6))
dev.off()

#------------------------------------------------------------------
# Check
#------------------------------------------------------------------

flqs0 <- lapply(output.c, "fbar")
df0 <- data.frame(om="c", metric="f", data=c(flqs0$c/flqs0$om))
flqs0 <- lapply(output.c, "ssb")
df0 <- rbind(df0, data.frame(om="c", metric="ssb", data=c(flqs0$c/flqs0$om)))
flqs0 <- lapply(output.c, "rec")
df0 <- rbind(df0, data.frame(om="c", metric="rec", data=c(flqs0$c/flqs0$om)))

# flqs0 <- lapply(output.cw, "fbar")
# df0 <- rbind(df0, data.frame(om="cw", metric="f", data=c(flqs0$cw/flqs0$om)))
# flqs0 <- lapply(output.cw, "ssb")
# df0 <- rbind(df0, data.frame(om="cw", metric="ssb", data=c(flqs0$cw/flqs0$om)))
# flqs0 <- lapply(output.cw, "rec")
# df0 <- rbind(df0, data.frame(om="cw", metric="rec", data=c(flqs0$cw/flqs0$om)))

flqs0 <- lapply(output.t, "fbar")
df0 <- rbind(df0, data.frame(om="t", metric="f", data=c(flqs0$t/flqs0$om)))
flqs0 <- lapply(output.t, "ssb")
df0 <- rbind(df0, data.frame(om="t", metric="ssb", data=c(flqs0$t/flqs0$om)))
flqs0 <- lapply(output.t, "rec")
df0 <- rbind(df0, data.frame(om="t", metric="rec", data=c(flqs0$t/flqs0$om)))

flqs0 <- lapply(output.b, "fbar")
df0 <- rbind(df0, data.frame(om="b", metric="f", data=c(flqs0$b/flqs0$om)))
flqs0 <- lapply(output.b, "ssb")
df0 <- rbind(df0, data.frame(om="b", metric="ssb", data=c(flqs0$b/flqs0$om)))
flqs0 <- lapply(output.b, "rec")
df0 <- rbind(df0, data.frame(om="b", metric="rec", data=c(flqs0$b/flqs0$om)))

flqs0 <- lapply(output.l, "fbar")
df0 <- rbind(df0, data.frame(om="l", metric="f", data=c(flqs0$l/flqs0$om)))
flqs0 <- lapply(output.l, "ssb")
df0 <- rbind(df0, data.frame(om="l", metric="ssb", data=c(flqs0$l/flqs0$om)))
flqs0 <- lapply(output.l, "rec")
df0 <- rbind(df0, data.frame(om="l", metric="rec", data=c(flqs0$l/flqs0$om)))

histogram(~data|om*metric, data=df0)

checkbar.df <- with(df0, tapply(data, list(om,metric), mean))
checksd.df <- with(df0, tapply(data, list(om,metric), sd))
checkmax.df <- with(df0, tapply(data, list(om,metric), max))
checkmin.df <- with(df0, tapply(data, list(om,metric), min))

kable(checkbar.df, digit=3, caption="Mean ratio between EM of OM and OM metrics")
kable(checksd.df, digit=3, caption="Standard deviation of ratio between EM of OM and OM metrics")
kable(checkmax.df, digit=3, caption="Max ratio between EM of OM and OM metrics")
kable(checkmin.df, digit=3, caption="Min ratio between EM of OM and OM metrics")

#------------------------------------------------------------------
# Save
#------------------------------------------------------------------

output.all <- list("Current" = output.c, "Then" = output.t, "Lorenz" = output.l, "Brodziak"= output.b)

save(checkbar.df,checkmax.df,checkmin.df,checksd.df,m.b,m.c,m.l,m.t,output.all, file="results.RData")
