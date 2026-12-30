#==================================================================
# script to compile results for the M paper
# EJ
# 20260709
#==================================================================
# Note:
# Expected regret asks how much you lose, on average, by not
# knowing the true scenario. It is a long-run cost of ignorance.
# Minimax regret asks how badly you could be wrong, at most,
# compared with the best choice in hindsight. It is a bound on
# disappointment.
#==================================================================
# Robustness means performing acceptably in every scenario, which
# is what minimax regret measures directly. Expected regret only
# tells you about average performance under the weights you
# assigned.
#------------------------------------------------------------------
# load
#------------------------------------------------------------------

library(data.table)
library(lattice)
load("results_dt.rda")

#------------------------------------------------------------------
# convergence (filter)
#------------------------------------------------------------------

conv.dt <- results[metric=="F",.(conv = 1 - mean(is.na(mp))), by = .(om_name, mp_name, stock)]
# sum across MPs for a OM = 1 (OM is decision)
conv.dt[, wt_om := conv / sum(conv), by = .(stock, om_name)]
# sum across OMs for a MP = 1 (MP is decision)
conv.dt[, wt_mp := conv / sum(conv), by = .(stock, mp_name)]

# remove non-convergence
to_remove <- results[metric == "F" & is.na(mp), .(iter, mp_name, om_name, stock)]
results <- results[!to_remove, on = .(iter, mp_name, om_name, stock)]

# remove metric S, difficult to compute automatically
results <- results[metric!="S"]

#------------------------------------------------------------------
# stats to compute regret
#------------------------------------------------------------------

results[, `:=`(lmp = log(mp), lom = log(om))]
# extension, weight bias and dispersion
wt <- 0.5

summ_metrics <- results[, {
  n   <- .N
  d   <- lmp - lom
  .(n    = n,
    d = d,
    mad = mad(d),
    med = median(d),
    l2n = sqrt(wt*median(d)^2 + (1-wt)*mad(d)^2)
  )
}, by = .(stock, metric, om_name, mp_name)]

summ_metrics <- merge(summ_metrics, conv.dt)
summ_metrics[mp_name!=om_name, `:=`(regret_mp = l2n - min(l2n)), by = .(stock, metric, mp_name)]
summ_metrics[mp_name!=om_name, `:=`(regret_om = l2n - min(l2n)), by = .(stock, metric, om_name)]

# check self replication bias, cases with abs(bias)>0.1 should be removed!?
check_bias <- summ_metrics[mp_name==om_name,
  .(bias = mean(med)),
  by = .(stock, metric, om_name, mp_name)]

#------------------------------------------------------------------
# question: most robust OM (om = decision) if misspecification
# (mp = scenario)
# use minmax
#------------------------------------------------------------------

# decision with minmax regret
mmr <- summ_metrics[mp_name!=om_name,
  .(max_regret = max(regret_mp)),
  by = .(stock, metric, om_name)][,
    .(decision = om_name[which.min(max_regret)], value = min(max_regret), stat = "l2n", rq = "OM", method="minmax"),
    by = .(stock, metric)]

regret.dt <- mmr

#------------------------------------------------------------------
# question: best performant MP (decision) to potential Ms (scenario)
# use expected regret
#------------------------------------------------------------------

# decision with expected (weighted mean) regret
er <- summ_metrics[mp_name!=om_name,
  .(e_regret = sum(regret_om*wt_mp)),
  by = .(stock, metric, mp_name)][,
    .(decision = mp_name[which.min(e_regret)], value = min(e_regret), stat = "l2n", rq = "MP", method="expected"),
    by = .(stock, metric)]

regret.dt <- rbind(regret.dt, er)

#------------------------------------------------------------------
# save
#------------------------------------------------------------------

save(regret.dt, summ_metrics, check.bias file="regret_bymetric.RData")
write.csv(regret.dt, file="regret_bymetric.csv")
write.csv(summ_metrics, file="summ_metrics.csv")
write.csv(check_bias, file="check_bias.csv")

#dcast(summ_metrics[mp_name!=om_name & stock == "hke1567" & metric == "F"], om_name ~ mp_name, value.var = "l2n")
