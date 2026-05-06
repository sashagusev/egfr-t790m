options(warn = -1)
library(ggplot2)

input_file = commandArgs(trailingOnly=TRUE)[1]
pop = commandArgs(trailingOnly=TRUE)[2]
dest_pop = commandArgs(trailingOnly=TRUE)[3]
out_dir = commandArgs(trailingOnly=TRUE)[4]
num_segments_to_sample = 5000
num_iterations = 50000
num_burnin = 0.25 * num_iterations
thin = 40

d = read.csv(input_file, header=TRUE, sep=",", stringsAsFactors=FALSE)
d = d[d$pop1 == pop,]
d = d[d$pop2 == dest_pop,]

# priors
t_post_min = 0
t_post_max = 6
t_settle_min = 6
t_settle_max = 17
t_pre_min = 17
t_pre_max = 150
#min_seg_length = 50/17 * 2 # = 5.882353
#min_seg_length = 5.0
min_seg_length = 8.0 # currently isn't doing anything?
#min_seg_length = 0.0

# simulate dataset or use empirical data:
if (pop == "sim1") {

    pre = rexp(7000, 50/50)
    pre = pre[pre > min_seg_length]
    settle = rexp(2500, 10/50)
    settle = settle[settle > min_seg_length]
    post = rexp(500, 1/50)
    post = post[post > min_seg_length]
    segments = c(pre, settle, post)
    print(paste0("expected omega_pre = ", length(pre)/length(segments)))
    print(paste0("expected omega_settle = ", length(settle)/length(segments)))
    print(paste0("expected omega_post = ", length(post)/length(segments)))

} else if (pop == "sim2") {

    pre = rexp(8900, 25/50)
    pre = pre[pre > min_seg_length]
    settle = rexp(1000, 9/50)
    settle = settle[settle > min_seg_length]
    post = rexp(100, 2/50)
    post = post[post > min_seg_length]
    segments = c(pre, settle, post)
    print(paste0("expected omega_pre = ", length(pre)/length(segments)))
    print(paste0("expected omega_settle = ", length(settle)/length(segments)))
    print(paste0("expected omega_post = ", length(post)/length(segments)))
  
} else {

    d = d[d$pop1 == pop & d$lengths > min_seg_length,] 

    if (nrow(d) == 0) {
        print(paste("No data found for dest", dest_pop, "and source", pop,"!"))
        q()
    } else {
        print(paste("Running analysis for dest", dest_pop, "and source", pop,"!"))
    }
    if (length(d$lengths) > 5000) {
        print(paste0("sampling ", num_segments_to_sample, " out of ", length(d$lengths), " observed segments..."))
        segments = sample(d$lengths, num_segments_to_sample)
    } else {
        print(paste0("using all ", length(d$lengths), " observed segments..."))
        segments = d$lengths
    } 
}

t_post_all = vector()
t_settle_all = vector()
t_pre_all = vector()
omega_post_all = vector()
omega_settle_all = vector()
omega_pre_all = vector()
likelihood_all = vector()
iterations_all = vector()

write_log = function(iteration, lnl, t_post, t_settle, t_pre, omegas) {
    # TODO write to file
    if (iteration %% 100 == 0)
        cat(iteration, "\t", lnl, "\t", t_post, "\t", t_settle, "\t", t_pre, "\n")
}

likelihood_per_segment = function(l_i, t_post, t_settle, t_pre, omegas) {

    # correct for segment length min threshold using CDF
    correction_post = 1/(1 - pexp(min_seg_length, rate=t_post/50))
    correction_settle = 1/(1 - pexp(min_seg_length, rate=t_settle/50))
    correction_pre = 1/(1 - pexp(min_seg_length, rate=t_pre/50))

    t1 = omegas[1] * dexp(l_i, rate=t_post/50) * correction_post
    t2 = omegas[2] * dexp(l_i, rate=t_settle/50) * correction_settle
    t3 = omegas[3] * dexp(l_i, rate=t_pre/50) * correction_pre
    return(t1 + t2 + t3)

}

# sample from Dirichlet([1,1,1])
sample_dirichlet = function() {
    y = rgamma(3, 1, 1)
    return(y/sum(y))
}

propose_omegas = function(omegas) {

    p = rbinom(1, 1, 0.5)
    p_size = 0.6
    if (p == 0)
        p_size = 0.01
    u = rnorm(1, 0, p_size)
    i = floor(runif(1, 1, 4))
    omegas[i] = omegas[i] + u
    if (omegas[i] < 0)
        omegas[i] = 0 - omegas[i]
    if (omegas[i] > 1)
        omegas[i] = 1 - (omegas[i] - 1)
    omegas = abs(omegas)
    return(omegas/(sum(omegas)))

}

propose_time = function(t, t_min, t_max) {

    # 10% make a big proposal
    # 45% medium
    # 45% very small proposal
    u = runif(1, 0, 1)
    if (u < 0.1) {
        p_size = 2
        t = t + rnorm(1, 0, p_size)
    } else if (u < 0.55) {
        p_size = 0.5
        t = t + t * rnorm(1, 0, p_size)
    } else {
        p_size = 0.1
        t = t + t * rnorm(1, 0, p_size)
    }
    if (t < t_min)
        t = t_min + (t_min - t)
    if (t > t_max)
        t = t_max - (t - t_max)
    return(t)
}

# initialize variables
t_post = runif(1, t_post_min, t_post_max)
t_settle = runif(1, t_settle_min, t_settle_max)
t_pre = runif(1, t_pre_min, t_pre_max)
omegas = sample_dirichlet()

# calculate initial probabilities
log_prior = dunif(t_post, t_post_min, t_post_max, log=TRUE) +
            dunif(t_settle, t_settle_min, t_settle_max, log=TRUE) +
            dunif(t_pre, t_pre_min, t_pre_max, log=TRUE) + log(2) 

log_likelihood = 0.0
for (l in segments) {
    lh = likelihood_per_segment(l, t_post, t_settle, t_pre, omegas)
    log_likelihood = log_likelihood + log(lh)
}

# write first sample
write_log(0, log_likelihood, t_post, t_settle, t_pre, omegas)
t_post_all = c(t_post_all, t_post)
t_settle_all = c(t_settle_all, t_settle)
t_pre_all = c(t_pre_all, t_pre)
omega_post_all = c(omega_post_all, omegas[1])
omega_settle_all = c(omega_settle_all, omegas[2])
omega_pre_all = c(omega_pre_all, omegas[3])
likelihood_all = c(likelihood_all, log_likelihood)
iterations_all = c(iterations_all, 0)

for (s in 1:num_iterations) {

    # propose new values
    t_post_p = t_post
    t_settle_p = t_settle
    t_pre_p = t_pre
    omegas_p = omegas
    u = runif(1, 0, 1)
    if (u < 0.25) 
        t_post_p = propose_time(t_post, t_post_min, t_post_max)
    else if (u < 0.5) 
        t_settle_p = propose_time(t_settle, t_settle_min, t_settle_max)
    else if (u < 0.75) 
        t_pre_p = propose_time(t_pre, t_pre_min, t_pre_max)
    else if (u < 1.0) 
        omegas_p = propose_omegas(omegas)

    # calculate acceptance ratio
    log_prior_p = dunif(t_post_p, t_post_min, t_post_max, log=TRUE) +
                  dunif(t_settle_p, t_settle_min, t_settle_max, log=TRUE) +
                  dunif(t_pre_p, t_pre_min, t_pre_max, log=TRUE) + log(2)

    log_likelihood_p = 0.0
    for (l in segments) {
        lh = likelihood_per_segment(l, t_post_p, t_settle_p, t_pre_p, omegas_p)
        log_likelihood_p = log_likelihood_p + log(lh)
    }

    r = (log_prior_p + log_likelihood_p) - (log_prior + log_likelihood)
    u = runif(1, 0, 1)
    if (!is.nan(r) & u < exp(r)) {
        # accept the proposed values
        log_prior = log_prior_p
        log_likelihood = log_likelihood_p
        t_post = t_post_p
        t_settle = t_settle_p
        t_pre = t_pre_p
        omegas = omegas_p
    }
    if (s %% thin == 0) {
        write_log(s, log_likelihood, t_post, t_settle, t_pre, omegas)
        t_post_all = c(t_post_all, t_post)
        t_settle_all = c(t_settle_all, t_settle)
        t_pre_all = c(t_pre_all, t_pre)
        omega_post_all = c(omega_post_all, omegas[1])
        omega_settle_all = c(omega_settle_all, omegas[2])
        omega_pre_all = c(omega_pre_all, omegas[3])
        likelihood_all = c(likelihood_all, log_likelihood)
        iterations_all = c(iterations_all, s)
    }
}

# summarize MCMC estimates
print(paste0("t_post = ", mean(t_post_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("t_post sd = ", sd(t_post_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("t_settle = ", mean(t_settle_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("t_settle sd = ", sd(t_settle_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("t_pre = ", mean(t_pre_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("t_pre sd = ", sd(t_pre_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("omega_post = ", mean(omega_post_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("omega_post sd = ", sd(omega_post_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("omega_settle = ", mean(omega_settle_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("omega_settle sd = ", sd(omega_settle_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("omega_pre = ", mean(omega_pre_all[(num_burnin/thin):length(iterations_all)])))
print(paste0("omega_pre sd = ", sd(omega_pre_all[(num_burnin/thin):length(iterations_all)])))

# save the MCMC trace
d = data.frame(t_post=t_post_all,
               t_settle=t_settle_all,
               t_pre=t_pre_all,
               omega_post=omega_post_all,
               omega_settle=omega_settle_all,
               omega_pre=omega_pre_all,
               log_likelihood=likelihood_all,
               iteration=iterations_all)
dir.create(out_dir, showWarnings=FALSE)
dir.create(paste0(out_dir, "/", pop, "_", dest_pop), showWarnings=FALSE)
write.csv(d, file=paste0(out_dir, "/", pop, "_", dest_pop, "/mcmc.csv"), row.names=FALSE)

# make some plots
p = ggplot(data=d) + geom_line(aes(x=iteration,y=omega_post), color="blue") + 
                     geom_line(aes(x=iteration,y=omega_settle), color="green") + 
                     geom_line(aes(x=iteration,y=omega_pre), color="salmon") + 
                     theme_classic() 
ggsave(paste0(out_dir, "/", pop, "_", dest_pop, "/trace_omegas.pdf"), p, height=3, width=5.5)

p = ggplot(data=d) + geom_line(aes(x=iteration,y=t_post), color="blue") + 
                     geom_line(aes(x=iteration,y=t_settle), color="green") + 
                     geom_line(aes(x=iteration,y=t_pre), color="salmon") + 
                     theme_classic() 
ggsave(paste0(out_dir, "/", pop, "_", dest_pop, "/trace_tmrca.pdf"), p, height=3, width=5.5)

p = ggplot(data=d) + geom_line(aes(x=iteration,y=log_likelihood), color="black") + 
                     theme_classic() 
ggsave(paste0(out_dir, "/", pop, "_", dest_pop, "/trace_likelihood.pdf"), p, height=3, width=5.5)

d = data.frame(t=c(t_post_all, t_settle_all, t_pre_all), 
               type=c(rep("post-settlement",length(t_post_all)),
                      rep("settlement",length(t_settle_all)),
                      rep("pre-settlement",length(t_pre_all))))

p = ggplot(data=d) + geom_density(aes(x=t, color=type, fill=type), alpha=0.3) + 
                     theme_classic() 
ggsave(paste0(out_dir, "/", pop, "_", dest_pop, "/density_tmrca.pdf"), p, height=3, width=5.5)