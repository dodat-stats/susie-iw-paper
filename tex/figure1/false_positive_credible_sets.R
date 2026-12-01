# Standalone experiment: false-positive credible sets at oracle versus large L.
# Source in RStudio. Plot-only edits reuse cached simulations and fit summaries.
# This file does not change Figure 1 or the manuscript.
library(reticulate)
library(susieR)
root <- normalizePath(".")
out_root <- file.path(root,"output/pdf/figure1-false-positive-sets")
cache_root <- file.path(root,"tex/figure1/false_positive_cache_eur")
work_root <- file.path(root,"tmp/pdfs/figure1-false-positive-sets")
dir.create(out_root,recursive=TRUE,showWarnings=FALSE)
dir.create(cache_root,recursive=TRUE,showWarnings=FALSE)

# 1. EUR shared-growth demography/rate/length from "RCC Ancestry simulation".
# Twenty independently seeded LD pairs and 50 association draws for Panel B.
# Each T is simulated separately. Comparisons share v within T; cross-T panels
# are sensitivity scenarios, not a paired experiment with a common study LD.
N <- 200000L; N0 <- 5000L; divergence_times <- 200L
J <- 1000L; L_true <- 3L; L_max <- 10L; h2 <- .01
ld_seeds <- 1:20; n_associations <- 50L; association_seed <- 1000L
length_bp <- 1000000L; recombination_rate <- 5e-9; mutation_rate <- 2.36e-8
coverage <- .95; min_abs_corr <- .5; rss_ridge <- 1e-4
max_iter <- 1000L; tol <- .001; refine <- FALSE
reuse_cache <- TRUE
analysis_policy <- "all_attempts"  # Include every fit, including iteration-limit fits.
show_plot <- interactive()  # Display in RStudio as well as exporting PDF/PNG.
plot_ymax <- 100  # Shared percentage axis for comparing divergence scenarios.
use_python("/usr/bin/python3",required=TRUE)
sp <- import("stdpopsim",convert=FALSE)

# 2. Actual study/reference LD, not the IW thumbnails used in Figure 1.
# Diploid dosages, study MAF >=1%, and SNPs polymorphic in both cohorts.
py_run_string("
import numpy as np, msprime, json

def make_demography(sp, T):
    assert 0 < T < 2040
    dem = sp.get_species('HomSap').get_demographic_model('OutOfAfrica_2T12').model.copy()
    dem.migration_matrix[:] = 0
    dem.events = [e for e in dem.events if not isinstance(e, msprime.MigrationRateChange)]
    eur = dem['EUR']
    changes = [e for e in dem.events if isinstance(e, msprime.PopulationParametersChange)
               and e.population in ('EUR', eur.id)]
    dem.add_population(name='REF', initial_size=eur.initial_size, growth_rate=eur.growth_rate)
    for e in changes:
        if e.time < T:
            dem.add_population_parameters_change(time=e.time, population='REF',
                initial_size=e.initial_size, growth_rate=e.growth_rate)
    dem.add_population_split(time=T, derived=['REF'], ancestral='EUR')
    dem['EUR'].initially_active = True
    dem['EUR'].default_sampling_time = 0
    dem.sort_events(); dem.validate()
    for epoch in dem.debug().epochs:
        eur, ref = [next(p for p in epoch.populations if p.name==name) for name in ('EUR','REF')]
        if epoch.start_time < T:
            assert eur.active and ref.active
            assert np.isclose(eur.start_size, ref.start_size) and np.isclose(eur.growth_rate, ref.growth_rate)
        else:
            assert not ref.active
    assert not np.any(dem.migration_matrix)
    return dem

def simulate_ld(sp, N, N0, T, J, length_bp, rec, mut, seed):
    dem = make_demography(sp, T)
    assert N <= dem['EUR'].initial_size and N0 <= dem['REF'].initial_size
    ts = msprime.sim_ancestry(samples={'EUR': N, 'REF': N0}, demography=dem,
        sequence_length=length_bp, recombination_rate=rec, ploidy=2,
        model=[msprime.DiscreteTimeWrightFisher(duration=100), msprime.StandardCoalescent()], random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=mut, model=msprime.JC69(), random_seed=seed+1)
    study, reference = ts.samples(population=dem['EUR'].id), ts.samples(population=dem['REF'].id)
    assert len(study)==2*N and len(reference)==2*N0
    nodes = np.r_[study, reference]
    ids = ts.tables.nodes.individual[nodes]
    assert np.all(ids >= 0) and np.array_equal(ids[::2], ids[1::2])
    rng = np.random.default_rng(seed+2)
    sites = [s.id for tree in ts.trees(tracked_samples=study) for s in tree.sites()
        if len(s.mutations)==1 and 0.01 <= tree.num_tracked_samples(s.mutations[0].node)/len(study) <= 0.99]
    n_candidates = len(sites)
    sites = rng.choice(sites, min(len(sites), max(1000, 2*J)), replace=False)
    ts = ts.delete_sites(np.setdiff1d(np.arange(ts.num_sites), sites))
    dosage, positions = [], []
    for variant in ts.variants(samples=nodes, isolated_as_missing=False):
        assert len(variant.alleles)==2 and np.all(variant.genotypes>=0)
        g = variant.genotypes.reshape(-1, 2).sum(axis=1, dtype=np.int8)
        if np.ptp(g[:N]) > 0 and np.ptp(g[N:]) > 0:
            dosage.append(g); positions.append(variant.site.position)
    if len(dosage) < J:
        raise ValueError('Too few shared SNPs: increase length_bp or reduce J.')
    ix = np.sort(rng.choice(len(dosage), J, replace=False))
    G = np.asarray(dosage, dtype=np.int8)[ix].T
    def ld(g):
        sums = g.sum(axis=0, dtype=float); cross = np.zeros((J,J))
        for start in range(0, len(g), 2000):
            x = g[start:start+2000].astype(float); cross += np.dot(x.T, x)
        cross -= np.outer(sums, sums)/len(g)
        sd = np.sqrt(np.diag(cross)); R = cross/sd[:,None]/sd[None,:]
        R = (R+R.T)/2; np.fill_diagonal(R, 1); return R
    return {'R': ld(G[:N]), 'R0': ld(G[N:]), 'position': np.asarray(positions)[ix],
            'n_MAF_candidates': n_candidates, 'n_shared_candidates': len(dosage),
            'eur_present_size': dem['EUR'].initial_size, 'eur_present_growth': dem['EUR'].growth_rate,
            'demography_json': json.dumps(dem.asdict()), 'demography_audit': str(dem.debug())}
")
# 3. Fit and summarize each T. Separate caches prevent stale reuse across T.
plot_results <- list()
for (T in divergence_times) {
  out <- file.path(out_root,paste0("T",T))
  cache <- file.path(cache_root,paste0("T",T))
  panel_work <- file.path(work_root,paste0("T",T))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  dir.create(panel_work,recursive=TRUE,showWarnings=FALSE)
  message("Starting divergence scenario T=",T)
ld_config <- list(N=N,N0=N0,T=T,J=J,length_bp=length_bp,
  rec=recombination_rate,mut=mutation_rate,model="EUR-shared-growth-v2",
  demographic_model="OutOfAfrica_2T12",migration=0,dtwf_generations=100,
  mutation_model="JC69",stdpopsim=py_eval("__import__('stdpopsim').__version__"))
run_config <- list(ld=ld_config,ld_seeds=ld_seeds,n_associations=n_associations,
  association_seed=association_seed,L_true=L_true,L_max=L_max,h2=h2,
  coverage=coverage,min_abs_corr=min_abs_corr,rss_ridge=rss_ridge,
  max_iter=max_iter,tol=tol,refine=refine,method_design="four-RSS-contrasts-v2",susieR=as.character(packageVersion("susieR")))
rss_function <- getExportedValue("susieR",intersect(
  c("susie_ss","susie_suff_stat"),getNamespaceExports("susieR"))[1])
methods <- c("In-sample RSS, Ltrue","In-sample RSS, Lmax",
             "Reference RSS, Ltrue","Reference RSS, Lmax")
n_methods <- length(methods)

get_ld <- function(seed) {
  path <- file.path(cache,paste0("ld_seed",seed,".rds"))
  if (reuse_cache && file.exists(path)) {
    x <- readRDS(path)
    if (identical(x$config,ld_config)) return(x$ld)
  }
  message("Simulating EUR shared-growth LD pair, seed ",seed," ...")
  ld <- py$simulate_ld(sp,N,N0,T,J,length_bp,
                      recombination_rate,mutation_rate,as.integer(seed))
  writeLines(ld$demography_json,file.path(cache,"demography.json"))
  writeLines(ld$demography_audit,file.path(cache,"demography-audit.txt"))
  stopifnot(nrow(ld$R)==J,nrow(ld$R0)==J,all(is.finite(ld$R)),all(is.finite(ld$R0)))
  saveRDS(list(config=ld_config,ld=ld),path)
  ld
}

# Fit one method; retain warnings/convergence rather than silently dropping runs.
fit_one <- function(v,XtX,purity_ld,L,causal) {
  warnings <- character()
  s <- withCallingHandlers(rss_function(
    XtX=XtX,Xty=N*v,yty=N,n=N,L=L,residual_variance=1,
    estimate_residual_variance=FALSE,scaled_prior_variance=.2,
    estimate_prior_variance=TRUE,standardize=FALSE,check_prior=FALSE,
    coverage=NULL,max_iter=max_iter,tol=tol,refine=refine),
    warning=function(w) {warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")})
  cs <- susie_get_cs(s,Xcorr=purity_ld,coverage=coverage,
                     min_abs_corr=min_abs_corr,n_purity=J)$cs
  false <- vapply(cs,function(x) !any(causal %in% x),logical(1))
  n_sets <- length(cs); n_false <- sum(false)
  data.frame(L=L,n_sets=n_sets,n_false=n_false,n_covered=n_sets-n_false,
    fp_proportion=if(n_sets) n_false/n_sets else NA_real_,
    causal_power=mean(causal %in% unlist(cs)),converged=isTRUE(s$converged),
    niter=s$niter,warnings=paste(unique(warnings),collapse=" | "),
    set_members=paste(vapply(cs,paste,character(1),collapse=","),collapse=";"))
}

# 3. Twenty independent LD pairs, 50 independently drawn effects/noise per pair.
# Within a draw, all four methods receive exactly the same beta and v.
# Cache each complete LD block, so a stopped run can resume without refitting it.
blocks <- vector("list",length(ld_seeds))
# Optional independent workers share caches, but own disjoint LD pairs.
# Default (no environment variables) runs/resumes everything and exports plots.
worker_id <- as.integer(Sys.getenv("FIGURE1_WORKER_ID","0"))
n_workers <- as.integer(Sys.getenv("FIGURE1_WORKERS","1"))
pair_indices <- seq_along(ld_seeds)
if (worker_id>0) pair_indices <- pair_indices[(pair_indices-1L) %% n_workers == worker_id-1L]
for (p in pair_indices) {
  path <- file.path(cache,paste0("results_20x50_pair",p,".rds"))
  prior_path <- file.path(cache,paste0("results_pair",p,".rds"))
  prior_results <- NULL
  if (reuse_cache && file.exists(path)) {
    x <- readRDS(path)
    if (identical(x$config,run_config) && nrow(x$results)==n_methods*n_associations) {
      blocks[[p]] <- x$results
      message("Reusing completed LD block ",p,"/",length(ld_seeds))
      next
    }
  }
  # Preserve compatible previous draws and resume partially completed blocks.
  candidate_path <- if(file.exists(path)) path else prior_path
  if (reuse_cache && file.exists(candidate_path)) {
    x <- readRDS(candidate_path)
    same_fields <- setdiff(names(run_config),c("ld_seeds","n_associations"))
    if (identical(x$config[same_fields],run_config[same_fields])) {
      prior_results <- subset(x$results,ld_seed==ld_seeds[p] & draw<=n_associations)
      stopifnot(all(table(prior_results$draw)==n_methods))
    }
  }
  ld <- get_ld(ld_seeds[p]); R <- ld$R; R0 <- ld$R0
  spectrum <- eigen(R,symmetric=TRUE)
  stopifnot(min(spectrum$values)>-1e-8)
  noise_sd <- sqrt(pmax(spectrum$values,0)/N)
  XtX_in <- N*((1-rss_ridge)*R+rss_ridge*diag(J))
  XtX_ref <- N*((1-rss_ridge)*R0+rss_ridge*diag(J))
  results <- vector("list",n_associations)
  for (r in seq_len(n_associations)) {
    if (!is.null(prior_results) && r %in% prior_results$draw) {
      results[[r]] <- subset(prior_results,draw==r)
      next
    }
    draw_seed <- as.integer(association_seed+p*1000L+r)
    set.seed(draw_seed)
    causal <- sort(sample.int(J,L_true)); beta <- numeric(J)
    beta[causal] <- sample(sqrt(seq_len(L_true)))*sample(c(-1,1),L_true,replace=TRUE)
    beta <- beta*sqrt(h2/((1-h2)*drop(crossprod(beta,R %*% beta))))
    v <- drop(R %*% beta+spectrum$vectors %*% (noise_sd*rnorm(J)))
    a <- fit_one(v,XtX_in,R,L_true,causal)
    b <- fit_one(v,XtX_in,R,L_max,causal)
    c <- fit_one(v,XtX_ref,R0,L_true,causal)
    d <- fit_one(v,XtX_ref,R0,L_max,causal)
    result <- rbind(a,b,c,d)
    result$method <- methods; result$ld_pair <- p; result$ld_seed <- ld_seeds[p]
    result$draw <- r; result$association_seed <- draw_seed
    result$causal <- paste(causal,collapse=",")
    result$causal_effects <- paste(signif(beta[causal],10),collapse=",")
    result$realized_h2 <- drop(crossprod(beta,R %*% beta))/(1+drop(crossprod(beta,R %*% beta)))
    results[[r]] <- result
    saveRDS(list(config=run_config,results=do.call(rbind,results)),path)
    message(sprintf("LD pair %d/%d, association %d/%d; converged %d/4",
                    p,length(ld_seeds),r,n_associations,sum(result$converged)))
  }
  blocks[[p]] <- do.call(rbind,results)
  saveRDS(list(config=run_config,results=blocks[[p]]),path)
  rm(ld,R,R0,spectrum,XtX_in,XtX_ref); gc(verbose=FALSE)
}
if (worker_id>0) quit(save="no",status=0)  # Export once, after every worker finishes.
results <- do.call(rbind,blocks)
stopifnot(analysis_policy %in% c("paired_converged","all_attempts"))
draw_key <- paste(results$ld_pair,results$draw,sep=":")
complete <- tapply(results$converged,draw_key,all)
results$all_methods_converged <- unname(complete[draw_key])
all_results <- results
write.csv(all_results,file.path(out,"per_fit_results.csv"),row.names=FALSE)
write.csv(unique(all_results[,c("ld_pair","draw","association_seed","all_methods_converged")]),
          file.path(out,"analysis_inclusion.csv"),row.names=FALSE)
convergence <- do.call(rbind,lapply(methods,function(m) {
  x <- subset(all_results,method==m)
  data.frame(method=m,attempted=nrow(x),converged=sum(x$converged),
             convergence_fraction=mean(x$converged))
}))
write.csv(convergence,file.path(out,"convergence_summary.csv"),row.names=FALSE)
if (analysis_policy=="paired_converged") results <- subset(all_results,all_methods_converged)
stopifnot(nrow(all_results)==n_methods*length(ld_seeds)*n_associations,
          all(abs(all_results$realized_h2-h2)<1e-10),
          length(unique(results$ld_pair))==length(ld_seeds))
n_attempted <- nrow(all_results)/n_methods; n_analyzed <- nrow(results)/n_methods
message(sprintf("Analyzing %d/%d matched draws under policy %s",n_analyzed,n_attempted,analysis_policy))

ld_diagnostics <- do.call(rbind,lapply(seq_along(ld_seeds),function(p) {
  x <- readRDS(file.path(cache,paste0("ld_seed",ld_seeds[p],".rds")))$ld
  data.frame(ld_pair=p,seed=ld_seeds[p],T=T,J=J,
    eur_present_size=x$eur_present_size,eur_present_growth=x$eur_present_growth,
    n_study_MAF_candidates=x$n_MAF_candidates,n_shared_candidates=x$n_shared_candidates,
    relative_frobenius=sqrt(sum((x$R-x$R0)^2)/sum(x$R^2)))
}))
write.csv(ld_diagnostics,file.path(out,"LD_diagnostics.csv"),row.names=FALSE)

# 4. Both averaging conventions. Zero-set fits have undefined FP proportion;
# retain their zero counts/power and report how many there are explicitly.
summarize <- function(d) data.frame(n_draws=nrow(d),zero_set_draws=sum(d$n_sets==0),
  mean_fp_proportion=if(all(is.na(d$fp_proportion))) NA_real_ else mean(d$fp_proportion,na.rm=TRUE),
  pooled_fp_proportion=if(sum(d$n_sets)) sum(d$n_false)/sum(d$n_sets) else NA_real_,
  total_sets=sum(d$n_sets),total_false_sets=sum(d$n_false),
  mean_sets=mean(d$n_sets),mean_false_sets=mean(d$n_false),mean_causal_power=mean(d$causal_power))
all_attempts_summary <- do.call(rbind,lapply(methods,function(m)
  cbind(method=m,summarize(subset(all_results,method==m)))))
write.csv(all_attempts_summary,file.path(out,"all_attempts_method_summary.csv"),row.names=FALSE)
by_pair <- do.call(rbind,lapply(seq_along(ld_seeds),function(p)
  do.call(rbind,lapply(methods,function(m)
    cbind(ld_pair=p,method=m,summarize(subset(results,ld_pair==p & method==m)))))))
overall <- do.call(rbind,lapply(methods,function(m) {
  d <- subset(results,method==m); x <- summarize(d)
  x$mean_fp_proportion <- mean(by_pair$mean_fp_proportion[by_pair$method==m],na.rm=TRUE)
  cbind(method=m,x)
}))
reference_true <- subset(results,method=="Reference RSS, Ltrue")
reference_max <- subset(results,method=="Reference RSS, Lmax")
stopifnot(identical(reference_true$association_seed,reference_max$association_seed))
reduction <- 1-sum(reference_true$n_false)/sum(reference_max$n_false)
relative_fdp_reduction <- 1-overall$mean_fp_proportion[3]/overall$mean_fp_proportion[4]
paired_counts <- data.frame(ld_pair=reference_true$ld_pair,draw=reference_true$draw,
  fp_Ltrue=reference_true$n_false,fp_Lmax=reference_max$n_false,
  change=reference_max$n_false-reference_true$n_false)
write.csv(by_pair,file.path(out,"by_LD_pair.csv"),row.names=FALSE)
write.csv(overall,file.path(out,"method_summary.csv"),row.names=FALSE)
write.csv(paired_counts,file.path(out,"paired_false_set_counts.csv"),row.names=FALSE)
write.csv(data.frame(false_set_count_reduction=reduction,
                    relative_fp_proportion_reduction=relative_fdp_reduction),
          file.path(out,"reduction_summary.csv"),row.names=FALSE)

# 5. One standalone panel. Bars = equal-LD-pair mean of per-draw proportions;
# unconnected points = each LD pair's mean. All attempts are included.
draw_false_sets <- function(main=sprintf("Divergence T = %d generations",T)) {
  par(mar=c(5.0,4.9,2.6,.7),mgp=c(3.2,.65,0),las=1,family="Helvetica")
  colors <- c("#888888","#444444","#0072B2","#D55E00")
  y <- 100*overall$mean_fp_proportion
  ymax <- if(is.null(plot_ymax)) max(20,10*ceiling(1.2*max(100*by_pair$mean_fp_proportion,na.rm=TRUE)/10)) else plot_ymax
  yticks <- pretty(c(0,ymax),n=4); yticks <- yticks[yticks>=0 & yticks<=ymax]
  plot(NA,xlim=c(.45,n_methods+.55),ylim=c(0,ymax),xaxs="i",yaxs="i",axes=FALSE,
       xlab="",ylab="False-positive credible sets (%)",cex.lab=1)
  abline(h=yticks,col="grey92",lwd=.65)
  for (i in seq_len(n_methods)) rect(i-.29,0,i+.29,y[i],col=adjustcolor(colors[i],alpha.f=.16),
                     border=colors[i],lwd=1.15)
  offsets <- seq(.34,.46,length.out=length(ld_seeds))  # Place LD-pair dots beside each bar.
  for (p in seq_along(ld_seeds)) {
    point_y <- 100*by_pair$mean_fp_proportion[by_pair$ld_pair==p]
    points(seq_len(n_methods)+offsets[p],point_y,pch=21,bg="white",col=colors,cex=.9,lwd=1.2,xpd=NA)
  }
  points(seq_len(n_methods),y,pch=18,col=colors,cex=1.3,xpd=NA)
  label_y <- y+.06*ymax
  text(seq_len(n_methods),pmin(label_y,.97*ymax),sprintf("%.1f%%",y),col=colors,font=2,cex=1.05)
  axis(2,at=yticks,labels=yticks,tck=-.02,cex.axis=.95)
  axis(1,at=seq_len(n_methods),labels=FALSE,tick=FALSE)
  mtext(c(sprintf("In-sample RSS\nL = %d",L_true),sprintf("In-sample RSS\nL = %d",L_max),
          sprintf("Reference RSS\nL = %d (oracle)",L_true),sprintf("Reference RSS\nL = %d",L_max)),
        side=1,at=seq_len(n_methods),line=1.15,cex=.95)
  box(bty="l",lwd=.8)
  title(main,cex.main=1.05,line=1,font.main=2)
  mtext(sprintf("%d LD pairs; %d/%d %s draws; circles = LD-pair means",length(ld_seeds),n_analyzed,n_attempted,if(analysis_policy=="paired_converged") "jointly converged" else "attempted"),
        side=1,line=3.3,cex=.75,col="grey35")
}
pdf(file.path(panel_work,"false-positive-credible-sets.pdf"),width=7.2,height=4.6,
    pointsize=11,family="Helvetica",useDingbats=FALSE)
tryCatch(draw_false_sets(),finally=dev.off())
poppler <- Sys.which("pdftoppm")
# Use local macOS fonts and a writable cache when rendering base-R PDFs.
font_cache <- file.path(cache,"fontconfig")
dir.create(font_cache,showWarnings=FALSE)
font_config <- file.path(cache,"fonts.conf")
writeLines(c('<?xml version="1.0"?>','<fontconfig>',
  '<dir>/System/Library/Fonts</dir>','<dir>/Library/Fonts</dir>',
  paste0('<cachedir>',font_cache,'</cachedir>'),'</fontconfig>'),font_config)
status <- system2(poppler,c("-singlefile","-r","220","-png",
  shQuote(file.path(panel_work,"false-positive-credible-sets.pdf")),
  shQuote(file.path(out,"false-positive-credible-sets"))),
  stdout=FALSE,stderr=file.path(cache,"render.log"),env=paste0("FONTCONFIG_FILE=",font_config))
if(status!=0) stop("PDF rendering failed")


# 6. Reproducible caption/settings and interpretation, generated from results.
writeLines(c(
  "False-positive credible sets under LD mismatch.",
  sprintf("%d actual EUR-like shared-growth LD pairs; N=%d, N0=%d, T=%d generations, J=%d, length=%d bp, recombination=%g, mutation=%g (JC69). Seeds: %s. Demography copies stdpopsim OutOfAfrica_2T12, removes ongoing migration, and gives the reference branch the same EUR size/growth history until merging into EUR at T. DTWF runs for 100 generations, then Hudson; the size history continues across the switch. All LD pairs are independently seeded under these settings; compatible cached realizations are reused. Demography audits and exact present-day sizes are in false_positive_cache_eur.",length(ld_seeds),N,N0,T,J,length_bp,recombination_rate,mutation_rate,paste(ld_seeds,collapse=",")),
  sprintf("For each pair, %d independent association datasets have %d random causal SNPs, heritability %.3g, and v ~ N(R*beta,R/N). Both causal effects and association noise are redrawn; all four fits share the same v within each draw. Study MAF >=1%% and reference polymorphism are enforced. This is the working Gaussian RSS simulation; no phenotypes or marginal t statistics are simulated.",n_associations,L_true,h2),
  sprintf("Methods: in-sample RSS L=%d and L=%d; reference RSS L=%d (oracle) and L=%d. All use fixed residual variance 1, common numerical ridge %g, estimated effect prior variances, tol=%g, max_iter=%d, refine=%s, susieR %s.",L_true,L_max,L_true,L_max,rss_ridge,tol,max_iter,refine,packageVersion("susieR")),
  sprintf("Analysis policy: %s; %d of %d matched association draws enter the main comparison. Under paired_converged, a draw enters only when ALL four fits converge; methods therefore use the same v draws. Every attempt, convergence flag and reported set is retained in per_fit_results.csv. all_attempts_method_summary.csv gives the unfiltered fixed-iteration sensitivity. With the default all_attempts policy, no fits are excluded for nonconvergence; all methods are evaluated at their final iterate under the common iteration budget. Convergence is reported separately.",analysis_policy,n_analyzed,n_attempted),
  sprintf("Credible sets have nominal coverage %.2f, minimum absolute pairwise LD correlation %.2f (using each fit's own LD), and no random subsampling for purity. A false-positive credible set contains no true causal SNP. The plot averages per-dataset false-set proportions within each LD pair, then equally across pairs; bars and filled diamonds show the overall mean; unconnected hollow circles beside each bar show individual LD-pair means. Zero-set fits have undefined proportions and are excluded from that proportion only, but retain zero false-set counts and zero power; counts are in method_summary.csv. The pooled false-set proportion (also exported) is total false sets / total retained sets, exactly 1 minus pooled coverage. No confidence intervals are shown.",coverage,min_abs_corr),
  sprintf("Oracle L reduced the total number of false-positive reference-RSS sets by %.2f%% (%d vs %d). This is a count-based reduction, not the relative change in the average false-set proportion (%.2f%%). Neither quantity is forced to be positive.",100*reduction,sum(reference_true$n_false),sum(reference_max$n_false),100*relative_fdp_reduction),
  "This pilot tests whether limiting L helps in the specified ancestry-mismatch setting. It does not establish that over-selection accounts for most false positives across all loci, mismatch regimes or methods. L is an upper bound on single-effect components, not the number of retained credible sets; setting L to truth is an oracle comparison unavailable in real data.",
  capture.output(print(overall,row.names=FALSE)),capture.output(print(convergence,row.names=FALSE)),
  capture.output(print(ld_diagnostics,row.names=FALSE)),capture.output(sessionInfo())),
  file.path(out,"caption-and-results.txt"))
print(overall,row.names=FALSE)
message(sprintf("False-set count reduction with oracle L: %.2f%%",100*reduction))
message("Standalone panel exported to ",out)

plot_results[[as.character(T)]] <- list(T=T,overall=overall,by_pair=by_pair,
  n_analyzed=n_analyzed,n_attempted=n_attempted)
}  # End divergence scenarios.

# 7. Combined standalone figure; individual panels above are intermediate PDFs.
# In RStudio: plot_comparison() redraws the results without simulations/refitting.
plot_comparison <- function() {
  previous <- par(no.readonly=TRUE); on.exit(par(previous))
  par(mfrow=c(1,length(divergence_times)),oma=c(0,0,2.2,0))
  for (T_plot in divergence_times) {
    x <- plot_results[[as.character(T_plot)]]
    # Private plot environment keeps per-T data separate and easy to inspect.
    draw <- draw_false_sets
    environment(draw) <- list2env(x,parent=environment(draw_false_sets))
    draw(main=sprintf("T = %d generations",T_plot))
  }
  mtext("False-positive credible sets under LD mismatch",side=3,outer=TRUE,
        line=.65,font=2,cex=1.10)
}
pdf(file.path(out_root,"false-positive-credible-sets.pdf"),
    width=6.3*length(divergence_times),height=4.8,pointsize=11,
    family="Helvetica",useDingbats=FALSE)
tryCatch(plot_comparison(),finally=dev.off())
status <- system2(poppler,c("-singlefile","-r","180","-png",
  shQuote(file.path(out_root,"false-positive-credible-sets.pdf")),
  shQuote(file.path(out_root,"false-positive-credible-sets"))),
  stdout=FALSE,stderr=file.path(work_root,"comparison-render.log"),
  env=paste0("FONTCONFIG_FILE=",font_config))
if(status!=0) stop("Comparison rendering failed")

# Consolidated tables include T explicitly; original per-T tables remain in T*/.
files <- list.files(file.path(out_root,paste0("T",divergence_times[1])),pattern="[.]csv$")
for (name in files) {
  tables <- lapply(divergence_times,function(t) {
    x <- read.csv(file.path(out_root,paste0("T",t),name),stringsAsFactors=FALSE)
    if (!"T" %in% names(x)) x <- cbind(T=t,x)
    x
  })
  write.csv(do.call(rbind,tables),file.path(out_root,name),row.names=FALSE)
}
writeLines(c("Divergence sensitivity comparison. All fits are included; no convergence filtering.",
  "Each T uses 20 independently seeded LD pairs and 50 associations per pair. Study LD and v are shared across methods within each T, but are generated separately across T. Common random seeds do not make this a common-study-LD comparison across T.",
  unlist(lapply(divergence_times,function(t) c(paste0("SCENARIO T=",t),
    readLines(file.path(out_root,paste0("T",t),"caption-and-results.txt")))))),
  file.path(out_root,"caption-and-results.txt"))
if(show_plot) plot_comparison()
message("Combined comparison exported to ",out_root)
