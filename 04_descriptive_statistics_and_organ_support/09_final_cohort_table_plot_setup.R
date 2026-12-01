stopifnot(Sys.getenv("RSTUDIO")=="1")
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(gridExtra)
})
model_root <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
out <- file.path(model_root,"V8对齐图表")
fig <- file.path(out,"figures")
tbl <- file.path(out,"tables")
audit <- file.path(out,"audit")
private <- file.path(out,"private")
manuscript <- "Manuscript_results_20261029"
refresh <- "数据和代码/model4871_refresh_20261018"
class_levels <- paste0("C",1:6)
db_keys <- c("MIMIC-IV","eICU","HiRID")
db_labels <- setNames(c("MIMIC-IV","eICU-CRD","HiRID"),db_keys)
db_colors <- setNames(c("#2166AC","#E58632","#3C9B70"),unname(db_labels))
class_colors <- setNames(c("#123F83","#E31C19","#39AA39","#258EAC","#875A92","#F2A48D"),class_levels)
fmt <- function(x) format(x,big.mark=",",trim=TRUE,scientific=FALSE)
model_file <- readRDS(file.path(model_root,"private/MIMIC-IV_selected_model.rds"))
fit <- model_file$fit
map <- model_file$display_mapping
stopifnot(fit$ns==4863L,fit$ng==6L,fit$conv==1L,setequal(map,1:6))
expected <- setNames(c(4863L,609L,1877L),db_keys)
post <- setNames(lapply(db_keys,function(db) {
  x <- fread(file.path(model_root,"private",paste0(db,"_posterior.csv")))
  stopifnot(nrow(x)==expected[[db]],!anyDuplicated(x$id),all(x$display %in% 1:6))
  x[,class:=paste0("C",display)]
  x
}),db_keys)
coverage <- fread(file.path(model_root,"三库冻结曲线与逐窗观测覆盖.csv"))
stopifnot(nrow(coverage)==216L,
  all(coverage$n_valid==coverage$only_on+coverage$only_off+coverage$mixed),
  all(coverage[,sum(n_valid),by=database]$V1==c(54132L,6024L,20711L)))
pub <- function(x,p) fwrite(x,file.path(audit,paste0(p,".csv")),bom=TRUE,na="")
save_fig <- function(p,stem,width,height) {
  f <- file.path(fig,stem)
  grDevices::quartz(type="pdf",file=paste0(f,".pdf"),width=width,height=height,
                    family="Helvetica",bg="white")
  tryCatch(if(inherits(p,"ggplot")) print(p) else {grid.newpage();grid.draw(p)},
           finally=grDevices::dev.off())
  ggsave(paste0(f,".jpg"),p,width=width,height=height,device=ragg::agg_jpeg,
         dpi=300,quality=96,bg="white",limitsize=FALSE)
  ggsave(paste0(f,".tiff"),p,width=width,height=height,device=ragg::agg_tiff,
         dpi=300,compression="lzw",bg="white",limitsize=FALSE)
  stopifnot(all(file.info(paste0(f,c(".pdf",".jpg",".tiff")))$size>0))
}
