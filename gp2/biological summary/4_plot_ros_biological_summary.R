# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Step 4: grouped biological means +/- SE, repeat points, ANOVA caption and Tukey brackets.
# Requires ggplot2 and ggpubr; reads saved statistics without rerunning tests.
# Usage: Rscript "4_plot_ros_biological_summary.R" [input-directory] [output-directory] [--overwrite]
# The current R installation can exit abnormally after successful export; verify files
# and the completion message. Existing outputs are protected unless --overwrite is explicit.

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
for (pkg in c('ggplot2','ggpubr')) if (!requireNamespace(pkg,quietly=TRUE)) stop('Missing package: ',pkg)
prepare_output(output, c('4_ros_biological_summary.pdf','4_plot_data.csv'))
biological_responses <- read_stage_csv('2_biological_responses.csv')
biological_summary <- read_stage_csv('2_biological_summary.csv')
plot_annotations <- read_stage_csv('3_plot_annotations.csv')
anova_results <- read_stage_csv('3_anova_results.csv')
posthoc_results <- read_stage_csv('3_posthoc_results.csv')
biological_responses$bio_repeat <- factor(biological_responses$bio_repeat,levels=c('R1','R2','R3'))
biological_responses$genotype <- factor(biological_responses$genotype,levels=c('Col-0','spe2'))
biological_responses$elicitor <- factor(biological_responses$elicitor,levels=c('ddH₂O','Flagellin22'))
if (nrow(biological_responses) != 12L || nrow(biological_summary) != 4L ||
    nrow(posthoc_results) != 6L || nrow(plot_annotations) != 5L ||
    anyNA(biological_responses[c('bio_repeat','genotype','elicitor')]) ||
    any(biological_responses$metric != 'sum_RLU') ||
    any(biological_responses$window_start_min != 0 | biological_responses$window_end_min != 60)) {
  stop('Invalid plotting inputs or response definition.')
}
for (i in seq_len(nrow(plot_annotations))) {
  a <- plot_annotations[i,]
  if (a$annotation_type == 'anova') {
    d <- anova_results[anova_results$term == a$term,]
    if (nrow(d) != 1L || abs(d$p_value-a$p_value) > 1e-12 ||
        abs(d$F_statistic-a$F_statistic) > 1e-9) stop('ANOVA annotation mismatch.')
  } else {
    d <- posthoc_results[posthoc_results$group1 == a$group1 & posthoc_results$group2 == a$group2,]
    if (nrow(d) != 1L || abs(d$p_adjusted-a$p_adjusted) > 1e-12) stop('Tukey annotation mismatch.')
  }
}

plot_data <- merge(biological_responses,
                    biological_summary[c('condition','n_bio','mean_e3','sd_e3','se_e3')],
                    by='condition',all.x=TRUE,sort=FALSE)
plot_data <- plot_data[order(plot_data$bio_repeat,match(plot_data$condition,condition_order)),]
plot_data$x_center <- match(plot_data$elicitor,c('ddH₂O','Flagellin22'))+
  ifelse(plot_data$genotype=='Col-0',-0.18,0.18)
plot_data$x_point <- plot_data$x_center+c(R1=-0.045,R2=0,R3=0.045)[as.character(plot_data$bio_repeat)]
biological_summary$x_center <- match(biological_summary$elicitor,c('ddH₂O','Flagellin22'))+
  ifelse(biological_summary$genotype=='Col-0',-0.18,0.18)
biological_summary$genotype <- factor(biological_summary$genotype,levels=c('Col-0','spe2'))
brackets <- plot_annotations[plot_annotations$annotation_type=='posthoc',]
anova_labels <- plot_annotations$label[plot_annotations$annotation_type=='anova']
# Keep the long ANOVA caption legible by wrapping its statistical line.
caption <- paste(
  'Bars: mean +/- SE of 3 biological repeats; points: experiment means (12 wells each).',
  'Blocked two-way ANOVA, with biological repeat as block:',
  paste(anova_labels[1:2],collapse='; '),
  anova_labels[3],
  'Brackets: Tukey-adjusted over all six condition pairs.',
  'Caution: only three repeats; influential observation and possible variance heterogeneity.',
  sep='\n'
)
p <- ggplot2::ggplot(biological_summary,
                      ggplot2::aes(x=x_center,y=mean_e3,fill=genotype))+
  ggplot2::geom_col(width=0.30,colour='#333333',linewidth=0.35)+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=mean_e3-se_e3,ymax=mean_e3+se_e3),
                          width=0.10,linewidth=0.4)+
  ggplot2::geom_point(data=plot_data,ggplot2::aes(x=x_point,y=response_e3,shape=bio_repeat),
                       inherit.aes=FALSE,size=2.3,colour='#222222')+
  ggplot2::scale_fill_manual(values=c('Col-0'='#4C78A8','spe2'='#F2A541'),name='Genotype')+
  ggplot2::scale_shape_manual(values=c(R1=16,R2=17,R3=15),name='Biological repeat')+
  ggplot2::scale_x_continuous(breaks=c(1,2),labels=expression(plain(ddH)[2]*plain(O), "Flagellin22"),
                              limits=c(0.5,2.5),expand=ggplot2::expansion(mult=0))+
  ggplot2::scale_y_continuous(expand=ggplot2::expansion(mult=c(0.02,0.08)))+
  ggpubr::stat_pvalue_manual(brackets,label='label',xmin='xmin',xmax='xmax',
                              y.position='y_position',tip.length=0.015,
                              bracket.size=0.3,label.size=3,inherit.aes=FALSE)+
  ggplot2::labs(title='gp2 | Biological-repeat ROS summary',
                 subtitle='Raw summed luminescence, 0-60 min',
                 x=NULL,
                 y=expression('Summed luminescence (' * 10^3 * ' RLU; 0-60 min)'),
                 caption=caption)+
  ggpubr::theme_pubr(base_size=10,base_family='sans')+
  ggplot2::theme(legend.position='top',legend.text=ggplot2::element_text(size=8),
                  legend.title=ggplot2::element_text(size=8),
                  plot.title=ggplot2::element_text(size=12,face='bold'),
                  plot.subtitle=ggplot2::element_text(size=9),
                  plot.caption=ggplot2::element_text(size=7,hjust=0,lineheight=1.15),
                  plot.margin=ggplot2::margin(8,10,8,8))+
  ggplot2::guides(fill=ggplot2::guide_legend(order=1),shape=ggplot2::guide_legend(order=2))
built <- ggplot2::ggplot_build(p)
stopifnot(nrow(built$data[[1L]])==4L,nrow(built$data[[2L]])==4L,nrow(built$data[[3L]])==12L)
stopifnot(isTRUE(all.equal(sort(built$data[[1L]]$y),sort(biological_summary$mean_e3))),
          isTRUE(all.equal(sort(built$data[[3L]]$y),sort(plot_data$response_e3))))


save_csv(plot_data, '4_plot_data.csv')
ggplot2::ggsave(file.path(output,'4_ros_biological_summary.pdf'),plot=p,width=180,height=140,
                 units='mm',device=grDevices::cairo_pdf,bg='white')
stopifnot(nrow(utils::read.csv(file.path(output,'4_plot_data.csv'), fileEncoding = "UTF-8")) == 12L,
          file.info(file.path(output,'4_ros_biological_summary.pdf'))$size > 0)
cat('STEP 4 COMPLETE: PDF and plot-data CSV saved; bar/point counts and values checked.\n')
cat('OUTPUT:', normalizePath(output, winslash='/'), '\n')
