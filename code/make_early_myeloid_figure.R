#!/usr/bin/env Rscript
# Early target-gene state and later myeloid allocation: association and specificity.
options(stringsAsFactors=FALSE)
args <- commandArgs(trailingOnly=TRUE)
data <- if(length(args)>=1) args[[1]] else file.path(getwd(),'validation','data')
output_dir <- if(length(args)>=2) args[[2]] else file.path(getwd(),'output','main')
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
pdf_backend <- if(identical(Sys.info()[['sysname']],'Darwin')) 'quartz' else if(capabilities('cairo')) 'cairo' else 'pdf'
font_family <- Sys.getenv('FIGURE_FONT_FAMILY',if(pdf_backend=='pdf') 'Helvetica' else 'Arial')
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(dplyr);library(ragg)})
output <- file.path(output_dir,'Early myeloid allocation.pdf')
read <- function(x) read.delim(file.path(data,x),check.names=FALSE)
blue <- '#356B91';teal <- '#288D86';grey <- '#939BA4';ink <- '#27343F'
base <- theme_classic(base_size=7.2,base_family=font_family) + theme(
 axis.line=element_line(linewidth=.35,colour=ink),axis.ticks=element_line(linewidth=.3,colour=ink),
 axis.text=element_text(colour=ink),axis.title=element_text(colour=ink),
 plot.title=element_text(face='bold',size=8.3,hjust=0,margin=margin(b=8)),
 plot.subtitle=element_text(size=6.6,margin=margin(b=7)),
 plot.margin=margin(7,9,7,8),legend.position='none')
known <- read('known_program_individual_paired_comparisons.tsv')
known$source <- factor(known$dataset,levels=c('cytokine','in_vitro'),labels=c('Cytokine\n1,001 clones','In vitro\n1,222 clones'))
pa <- ggplot(known,aes(y=source,x=brier_difference)) + geom_vline(xintercept=0,colour=grey,linewidth=.35) +
 geom_errorbar(aes(xmin=family_low,xmax=family_high),orientation='y',width=.13,linewidth=.6,colour=blue)+
 geom_point(shape=21,size=2.6,fill=blue,colour='white',stroke=.3)+
 scale_x_continuous(breaks=c(-.004,-.002,0),labels=c('-0.004','-0.002','0'),limits=c(-.0041,.00025))+
 labs(title='Information beyond known markers',subtitle='40 individual RNAs + six programmes + sampling covariates',x='Brier difference after adding expression state',y=NULL)+base+
 theme(axis.title.x=element_text(size=7),axis.text.y=element_text(lineheight=.95))
disc <- read('comprehensive_regulon_discovery.tsv') %>% filter(source=='Nfat5')
master <- read('comprehensive_regulon_master_all_confirmations.tsv') %>% filter(source=='Nfat5')
external <- read('external_hematopoiesis_celltag_regulon_results.tsv') %>% filter(source=='Nfat5')
effects <- data.frame(source=factor(c('In vitro\n380 clones','Cytokine\n357 clones','CellTag-multi\n231 clones'),levels=c('CellTag-multi\n231 clones','Cytokine\n357 clones','In vitro\n380 clones')),
 beta=c(disc$beta,master$beta,external$beta),lo=c(disc$ci_low,master$ci_low,external$ci_low),hi=c(disc$ci_high,master$ci_high,external$ci_high),
 label=c('Discovery q = 0.021','Follow-up q = 0.009','External q = 0.759'),colour=c(blue,teal,grey))
pb <- ggplot(effects,aes(x=beta,y=source))+geom_vline(xintercept=0,colour=grey,linewidth=.35)+
 geom_errorbar(aes(xmin=lo,xmax=hi,colour=colour),orientation='y',width=.14,linewidth=.6)+
 geom_point(aes(fill=colour),shape=21,size=2.7,colour='white',stroke=.3)+
 geom_text(aes(x=-.146,label=label),hjust=0,nudge_y=.34,size=2.2,colour=ink)+
 scale_colour_identity()+scale_fill_identity()+scale_x_continuous(limits=c(-.15,.035),breaks=c(-.12,-.08,-.04,0))+
 labs(title='An early target-gene state tracks allocation',subtitle='18 NFAT5-annotated targets; Nfat5 RNA adjusted',x='Change in later neutrophil share per score SD',y=NULL)+base
random <- read('regulon_specificity_random_betas.tsv') %>% filter(regulator=='Nfat5')
# The exact field names are checked so no implicit source or column is substituted.
stopifnot(nrow(random)==1000,'beta' %in% names(random))
pc <- ggplot(random,aes(x=beta))+geom_histogram(binwidth=.005,boundary=0,fill='#CED8E0',colour='white',linewidth=.2)+
 geom_vline(xintercept=master$beta,colour=teal,linewidth=.85)+
 annotate('text',x=-.046,y=Inf,label='Observed',angle=90,hjust=1.1,vjust=-.7,size=2.4,colour=teal)+
 annotate('text',x=.042,y=Inf,label='1,000 matched sets\nDirectional P = 0.003\nSix-test q = 0.018',hjust=1,vjust=1.25,size=2.4,lineheight=1.3,colour=ink)+
 scale_x_continuous(breaks=c(-.04,0,.04,.08))+
 scale_y_continuous(expand=expansion(mult=c(0,.2)))+
 labs(title='Target-set specificity',subtitle='Matched expression, detection and network degree',x='Adjusted cytokine coefficient',y='Random gene sets')+base
loto <- read('regulon_specificity_leave_one_target_out.tsv') %>% filter(regulator=='Nfat5')
loto$removed_target <- factor(loto$removed_target,levels=rev(sort(loto$removed_target)))
pd <- ggplot(loto,aes(y=removed_target,x=beta))+
 geom_vline(xintercept=0,colour=grey,linewidth=.35)+
 geom_vline(xintercept=master$beta,colour=teal,linetype='dashed',linewidth=.35)+
 geom_errorbar(aes(xmin=ci_low,xmax=ci_high),orientation='y',width=.18,linewidth=.35,colour='#8EBFB8')+
 geom_point(size=1.25,colour=teal)+
 scale_x_continuous(limits=c(-.085,.003),breaks=c(-.08,-.04,0))+
 labs(title='No single target drives the association',subtitle='Each row omits one target; 95% pointwise intervals',x='Adjusted cytokine coefficient',y='Omitted target')+base+
 theme(axis.text.y=element_text(size=6.2),axis.title.y=element_text(margin=margin(r=4)))
figure <- (pa+pb)/(pc+pd)+plot_layout(heights=c(.83,1.25))+plot_annotation(tag_levels='a',theme=theme(plot.tag=element_text(face='bold',size=10,family=font_family),plot.tag.position=c(0,1)))
stopifnot(nrow(effects)==3,nrow(loto)==18,all(loto$ci_high<0))
if(pdf_backend=='quartz') grDevices::quartz(type='pdf',file=output,width=7.205,height=6.1,family=font_family) else if(pdf_backend=='cairo') grDevices::cairo_pdf(filename=output,width=7.205,height=6.1,family=font_family) else grDevices::pdf(file=output,width=7.205,height=6.1,family=font_family);print(figure);dev.off()
preview <- file.path(output_dir,'Early myeloid allocation.png')
agg_png(preview,width=183,height=155,units='mm',res=180);print(figure);dev.off()
