# Utility script for generating summary plots from model output tables.
source(file.path(Sys.getenv("BALANCE_CODE_ROOT", "."), "scripts/00_setup.R"))
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript scripts/10_plot_summary_adapter.R results.csv output_stem")
d <- fread(args[1])
if (!nrow(d)) stop("Result table is empty.")
save_plot <- function(p, stem, width=9, height=6) {
  if (grepl("/",stem,fixed=TRUE)||grepl(intToUtf8(92),stem,fixed=TRUE)) stop("Use a filename stem without directories.")
  ggsave(file.path(PACKAGE_ROOT,"figures",paste0(stem,".pdf")),p,width=width,height=height)
  ggsave(file.path(PACKAGE_ROOT,"figures",paste0(stem,".png")),p,width=width,height=height,dpi=600)
}
if (all(c("HR","CI_low","CI_high") %in% names(d))) {
  if(any(!is.finite(as.matrix(d[,.(HR,CI_low,CI_high)])))||any(d$CI_low<=0|d$CI_low>d$HR|d$HR>d$CI_high))
    stop("Invalid HR/confidence-interval rows; inspect the result table.")
  fields <- intersect(c("Cohort","OutcomeLabel","Outcome","Endpoint","Model","Term","Group"),names(d))
  if (!length(fields)) stop("No label columns found.")
  d[, Label:=do.call(paste,c(.SD,sep=" | ")),.SDcols=fields]
  # Keep every row. Split dense tables into pages rather than silently dropping contrasts.
  for (page in seq_len(ceiling(nrow(d)/24))) {
    z <- d[seq.int((page-1L)*24L+1L,min(page*24L,nrow(d)))]
    z[,Row:=factor(seq_len(.N),levels=rev(seq_len(.N)))]
    p <- ggplot(z,aes(x=HR,y=Row))+geom_vline(xintercept=1,linetype=2,colour="grey60")+
      geom_segment(aes(x=CI_low,xend=CI_high,yend=Row))+geom_point(colour="#24688D",size=2)+
      scale_x_log10()+scale_y_discrete(labels=setNames(z$Label,z$Row))+
      labs(x="Hazard ratio (95% confidence interval)",y=NULL)+theme_bw(base_size=10)
    save_plot(p,paste0(args[2],"_",page),width=12,height=max(4,0.25*nrow(z)+1.5))
  }
} else if (all(c("Beta","P_value","FDR_BH_2916") %in% names(d))) {
  if(any(!is.finite(as.matrix(d[,.(Beta,P_value,FDR_BH_2916)])))||any(d$P_value<0|d$P_value>1|d$FDR_BH_2916<0|d$FDR_BH_2916>1))
    stop("Invalid protein coefficient/P/FDR rows; inspect the result table.")
  p <- ggplot(d,aes(Beta,-log10(pmax(P_value,.Machine$double.xmin)),colour=FDR_BH_2916<0.05))+
    geom_point(alpha=0.65,size=1)+scale_colour_manual(values=c("grey70","#24688D"))+
    labs(x="Adjusted coefficient",y="-log10(P)",colour="BH FDR <0.05")+theme_bw()
  save_plot(p,args[2])
} else if (all(c("Beta","CI_low","CI_high") %in% names(d))) {
  if(any(!is.finite(as.matrix(d[,.(Beta,CI_low,CI_high)])))||any(d$CI_low>d$Beta|d$Beta>d$CI_high))
    stop("Invalid coefficient/confidence-interval rows; inspect the result table.")
  fields <- intersect(c("Cohort","Outcome","ExposureLabel","Model","Term"),names(d))
  if(!length(fields)) stop("No coefficient label columns found.")
  d[,Label:=do.call(paste,c(.SD,sep=" | ")),.SDcols=fields]
  for(page in seq_len(ceiling(nrow(d)/24))) {
    z <- d[seq.int((page-1L)*24L+1L,min(page*24L,nrow(d)))]
    z[,Row:=factor(seq_len(.N),levels=rev(seq_len(.N)))]
    p <- ggplot(z,aes(Beta,Row))+geom_vline(xintercept=0,linetype=2,colour="grey60")+
      geom_segment(aes(x=CI_low,xend=CI_high,yend=Row))+geom_point(colour="#24688D")+
      scale_y_discrete(labels=setNames(z$Label,z$Row))+labs(x="Coefficient (95% confidence interval)",y=NULL)+theme_bw(base_size=10)
    save_plot(p,paste0(args[2],"_",page),width=12,height=max(4,0.25*nrow(z)+1.5))
  }
} else stop("Expected HR/CI, coefficient/CI or protein Beta/P/FDR columns. No output generated.")
