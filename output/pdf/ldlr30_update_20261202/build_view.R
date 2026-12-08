# Build all plot inputs exclusively from the new 273-fit export.
root <- normalizePath('.')
out <- file.path(root,'output/pdf/ldlr30_update_20261202')
source('susieRobust-main/AoU-30-loci/36_ldl_three_case_figures/local_figure_helpers.R')
# Reuse the tested converter, without running its APOE/APOB calls.
for(e in parse('output/pdf/ldl_simulation_matched_update/build_views.R'))
  if(is.call(e) && identical(e[[1]],as.name('<-')) && is.symbol(e[[2]]) &&
     as.character(e[[2]])=='convert') eval(e)
folder <- 'AoU-results/LDL/simulation-matched/ldl_ldlr30_sim_matched_plot_data/plot_data/LDLR_SMARCA4_LDL'
variants <- read.delim(file.path(folder,'variants.tsv'))
ids <- c('chr19:11091630:G:T','chr19:11120527:G:A','chr19:11131631:G:C','chr19:11105941:G:A')
rsids <- c('rs6511720','rs72658867','rs2738464','rs10422256')
hits <- match(ids,variants$variant_id);stopifnot(!anyNA(hits))
c <- list(locus='LDLR_SMARCA4_LDL',d=list(variants=variants),hits=hits,pointer_anchor_left=.30,
  annotations=data.frame(number=LETTERS[1:4],variant_id=ids,variant_index=hits,label=rsids,
                         side=c('left','left','right','right')))
v <- list(case=c,replication=1L,x_axis='index',variance_scale='sum',connect_replications=FALSE,
          show_cs_legend=FALSE,full_label_panel='none',
          pointer_panels=c('A2','A3',paste0('B',1:3),paste0('C',1:3),paste0('D',1:3)))
convert('LDLR_SMARCA4_LDL','ldl_ldlr30_sim_matched',v)
v <- readRDS(file.path(out,'LDLR_SMARCA4_LDL_view.rds'))
c <- v$case
stopifnot(c$B==30,c$J==2484,c$p==2561)
v$selected_fits <- subset(c$d$fit_summary,replication==1)
v$selected_hits <- do.call(rbind,lapply(c$sizes,function(n)do.call(rbind,lapply(c$methods,function(m)
  data.frame(n_reference=as.integer(n),method=m,variant_id=ids,PIP=c$d$pip[hits,'1',n,m])))))
c$agreement <- data.frame(locus=c$locus,rss_cs=length(canonical_sets(c$baseline_cs,'RSS')),
 iw_cs=length(canonical_sets(c$baseline_cs,'IW')),rp_cs=length(canonical_sets(c$baseline_cs,'RSparsePro')))
v$case <- c
saveRDS(v,file.path(out,'LDLR_SMARCA4_LDL_view.rds'))
