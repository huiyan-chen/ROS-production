# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Step 3: blocked genotype-by-elicitor ANOVA and one Tukey-adjusted family of six pairs.
# Requires emmeans; uses the existing project-local R library when available.
# Usage: Rscript "3_compare_ros_repeats.R" [input-directory] [output-directory] [--overwrite]
# The current R installation can exit abnormally at shutdown after packages load;
# check the completion message and verify exported results if that recurs.

cli <- commandArgs(trailingOnly = TRUE)
overwrite <- '--overwrite' %in% cli
cli <- cli[cli != '--overwrite']
script_arg <- grep('^--file=', commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub('^--file=', '', script_arg[1L]), winslash = '/'))
} else normalizePath('gp2/biological summary', winslash = '/')
repo_root <- normalizePath(file.path(script_dir, '..', '..'), winslash = '/')
prepare_output <- function(output, names) {
  if (!overwrite && any(file.exists(file.path(output, names)))) {
    stop('Stage outputs already exist. Choose a new directory or explicitly add --overwrite.')
  }
  if (!dir.exists(output) && !dir.create(output, recursive = TRUE)) stop('Cannot create output directory.')
}
save_csv <- function(x, name) utils::write.csv(x, file.path(output, name), row.names = FALSE, na = '', fileEncoding = "UTF-8")
read_stage_csv <- function(name) {
  path <- file.path(input, name)
  if (!file.exists(path)) stop('Required input missing: ', path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c('', 'NA'), fileEncoding = "UTF-8")
}
condition_order <- c('Col-0 + ddH₂O', 'Col-0 + Flagellin22', 'spe2 + ddH₂O', 'spe2 + Flagellin22')

local_library <- file.path(repo_root, 'output test 2', '.r-library')
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))

input <- if (length(cli)) cli[1L] else script_dir
output <- if (length(cli) >= 2L) cli[2L] else input
if (!requireNamespace('emmeans', quietly=TRUE)) stop('Install emmeans before running step 3.')
prepare_output(output, c('3_anova_results.csv','3_posthoc_results.csv','3_plot_annotations.csv'))
biological_responses <- read_stage_csv('2_biological_responses.csv')
biological_summary <- read_stage_csv('2_biological_summary.csv')
required <- c('bio_repeat','genotype','elicitor','condition','response_e3','n_wells','replicate_structure_status')
if (!all(required %in% names(biological_responses)) ||
    nrow(biological_responses) != 12L || anyNA(biological_responses$response_e3)) stop('Invalid biological response table.')
if (anyNA(biological_responses$replicate_structure_status) ||
    any(!grepl('User-specified three biological repeats', biological_responses$replicate_structure_status, fixed=TRUE))) {
  stop('Confirm replicate structure before inferential analysis.')
}
biological_responses$bio_repeat <- factor(biological_responses$bio_repeat,levels=c('R1','R2','R3'))
biological_responses$genotype <- factor(biological_responses$genotype,levels=c('Col-0','spe2'))
biological_responses$elicitor <- factor(biological_responses$elicitor,levels=c('ddH₂O','Flagellin22'))
if (anyNA(biological_responses[c('bio_repeat','genotype','elicitor')]) ||
    any(table(biological_responses$bio_repeat,biological_responses$genotype,biological_responses$elicitor) != 1L) ||
    any(biological_responses$window_start_min != 0 | biological_responses$window_end_min != 60) ||
    any(biological_responses$metric != 'sum_RLU')) stop('Incomplete or incompatible biological design.')

fit <- stats::aov(response_e3 ~ bio_repeat + genotype * elicitor, data=biological_responses)
if (fit$rank!=6L || stats::df.residual(fit)!=6L) stop('Unexpected model rank or residual degrees of freedom.')
shapiro <- stats::shapiro.test(stats::residuals(fit))
cooks <- stats::cooks.distance(fit)
residual_sd <- tapply(stats::residuals(fit),
                      interaction(biological_responses$genotype,biological_responses$elicitor),stats::sd)
diagnostic_note <- paste0(
  'Model-based inference with diagnostic caution: n=3 biological repeats; ',
  'max Cooks D=',formatC(max(cooks),digits=3,format='f'),
  '; residual SD varies by condition; normality test cannot establish assumptions. ',
  'All observations retained; no transformation or exclusion.'
)
model_status <- 'fitted_with_diagnostic_caution'
anova_table <- as.data.frame(stats::anova(fit))
anova_results <- data.frame(
  term=trimws(rownames(anova_table)),df_num=anova_table$Df,
  df_residual=stats::df.residual(fit),sum_sq=anova_table[['Sum Sq']],
  mean_sq=anova_table[['Mean Sq']],F_statistic=anova_table[['F value']],
  p_value=anova_table[['Pr(>F)']],
  model_formula='response_e3 ~ bio_repeat + genotype * elicitor',
  metric='sum_RLU',window_start_min=0,window_end_min=60,
  response_unit='10^3 RLU',model_status=model_status,diagnostic_note=diagnostic_note,
  shapiro_residual_p=shapiro$p.value,max_cooks_distance=max(cooks),
  residual_sd_min=min(residual_sd),residual_sd_max=max(residual_sd),
  R_version=R.version.string,emmeans_version=as.character(utils::packageVersion('emmeans'))
)
emm <- emmeans::emmeans(fit, ~ genotype * elicitor)
emm_grid <- as.data.frame(emm)
contrasts <- pairs(emm,adjust='tukey')
post <- as.data.frame(summary(contrasts,infer=c(TRUE,TRUE),adjust='tukey',level=0.95))
coefficients <- as.data.frame(stats::coef(contrasts))
contrast_columns <- grep('^c[.]',names(coefficients),value=TRUE)
if (length(contrast_columns)!=6L || nrow(post)!=6L) stop('Expected a single family of six pairwise contrasts.')
posthoc_parts <- lapply(seq_len(nrow(post)),function(i) {
  coefficient <- coefficients[[contrast_columns[i]]]
  a <- coefficients[which(coefficient==1),c('genotype','elicitor'),drop=FALSE]
  b <- coefficients[which(coefficient== -1),c('genotype','elicitor'),drop=FALSE]
  if (nrow(a)!=1L || nrow(b)!=1L) stop('Unexpected pairwise coefficient pattern.')
  data.frame(group1=paste(a$genotype,a$elicitor,sep=' + '),
             group2=paste(b$genotype,b$elicitor,sep=' + '),
             genotype1=as.character(a$genotype),elicitor1=as.character(a$elicitor),
             genotype2=as.character(b$genotype),elicitor2=as.character(b$elicitor),
             direction='group1 - group2',estimate_e3=post$estimate[i],SE_e3=post$SE[i],df=post$df[i],
             t_ratio=post$t.ratio[i],p_adjusted=post$p.value[i],
             lower_95_e3=post$lower.CL[i],upper_95_e3=post$upper.CL[i],
             adjustment='tukey',family='All six pairs among four genotype-elicitor combinations',
             alpha=0.05,model_status=model_status)
})
posthoc_results <- do.call(rbind,posthoc_parts)
pair_keys <- apply(posthoc_results[c('group1','group2')],1,function(x) paste(sort(x),collapse='|'))
stopifnot(!anyDuplicated(pair_keys),all(posthoc_results$p_adjusted>=0 & posthoc_results$p_adjusted<=1))
format_p <- function(p) {
  if (is.na(p)) return('unavailable')
  if (p<0.001) return('< 0.001')
  paste0('= ',formatC(p,digits=3,format='f'))
}
terms <- c('genotype','elicitor','genotype:elicitor')
term_titles <- c('Genotype','Elicitor','Genotype x elicitor')
annotations <- lapply(seq_along(terms),function(i) {
  d <- anova_results[anova_results$term==terms[i],]
  data.frame(annotation_type='anova',term=terms[i],group1=NA_character_,group2=NA_character_,
             F_statistic=d$F_statistic,df_num=d$df_num,df_den=d$df_residual,
             p_value=d$p_value,p_adjusted=NA_real_,adjustment='none',
             label=paste0(term_titles[i],': F(',d$df_num,', ',d$df_residual,') = ',
                          formatC(d$F_statistic,digits=2,format='f'),', p ',format_p(d$p_value)),
             xmin=NA_real_,xmax=NA_real_,y_position=NA_real_,model_status=model_status)
})
upper_scale <- max(c(biological_responses$response_e3,
                     biological_summary$mean_e3+biological_summary$se_e3))
for (elicitor in c('ddH₂O','Flagellin22')) {
  i <- which(posthoc_results$elicitor1==elicitor & posthoc_results$elicitor2==elicitor &
              posthoc_results$genotype1!=posthoc_results$genotype2)
  if (length(i)!=1L) stop('Expected one genotype comparison within each elicitor.')
  d <- posthoc_results[i,]
  center <- match(elicitor,c('ddH₂O','Flagellin22'))
  ymax <- max(c(biological_responses$response_e3[biological_responses$elicitor==elicitor],
                biological_summary$mean_e3[biological_summary$elicitor==elicitor]+
                  biological_summary$se_e3[biological_summary$elicitor==elicitor]))
  annotations[[length(annotations)+1L]] <- data.frame(
    annotation_type='posthoc',term=NA_character_,group1=d$group1,group2=d$group2,
    F_statistic=NA_real_,df_num=NA_real_,df_den=d$df,p_value=NA_real_,
    p_adjusted=d$p_adjusted,adjustment='tukey',
    label=paste0('Tukey p ',format_p(d$p_adjusted)),
    xmin=center-0.18,xmax=center+0.18,y_position=ymax+0.07*upper_scale,model_status=model_status)
}
plot_annotations <- do.call(rbind,annotations)


# Independent base-R Tukey calculation for the equivalent four-cell model.
biological_responses$condition <- factor(biological_responses$condition,levels=condition_order)
cell_fit <- stats::aov(response_e3 ~ bio_repeat + condition,data=biological_responses)
base_tukey <- stats::TukeyHSD(cell_fit,which='condition')$condition
for (i in seq_len(nrow(posthoc_results))) {
  d <- posthoc_results[i,]
  key <- paste0(d$group2,'-',d$group1)
  reverse_key <- paste0(d$group1,'-',d$group2)
  if (key %in% rownames(base_tukey)) {
    stopifnot(abs(d$p_adjusted-base_tukey[key,'p adj'])<1e-8,
              abs(d$estimate_e3+base_tukey[key,'diff'])<1e-8)
  } else if (reverse_key %in% rownames(base_tukey)) {
    stopifnot(abs(d$p_adjusted-base_tukey[reverse_key,'p adj'])<1e-8,
              abs(d$estimate_e3-base_tukey[reverse_key,'diff'])<1e-8)
  } else stop('Cannot reconcile Tukey pair identity.')
}


save_csv(anova_results, '3_anova_results.csv')
save_csv(posthoc_results, '3_posthoc_results.csv')
save_csv(plot_annotations, '3_plot_annotations.csv')
cat('STEP 3 COMPLETE: blocked factorial ANOVA; six Tukey comparisons; five annotation rows.\n')
cat('CHECK: all six emmeans comparisons matched base-R TukeyHSD.\n')
cat('DIAGNOSTIC:', diagnostic_note, '\n')
cat('OUTPUT:', normalizePath(output, winslash='/'), '\n')
