suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(grid); library(gridExtra); library(survival)
})
setDTthreads(2)
root <- "修改_1/V15图件更新_20261128"
stage <- file.path(root,"staging")
published <- "修改_1/总结_1/V15版材料"
project <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
old <- file.path(project,"V8对齐图表")
audit <- file.path(old,"audit")
v15 <- "修改_1/V15_地标联动核查_20261128"
classes <- paste0("C",1:6)
colors <- setNames(c("#0072B2","#D55E00","#009E73","#5A4D41","#CC79A7","#6B9BC3"),classes)
original_colors <- setNames(c("#123F83","#E31C19","#39AA39","#258EAC","#875A92","#F2A48D"),classes)
fmt <- scales::label_comma()
per <- scales::label_percent(accuracy=1)
export <- function(g,name,w,h,main=FALSE,dpi=300) {
  if (main) {
    jp <- file.path(stage,"主图_V15/JPG",paste0(name,".jpg"))
    tp <- file.path(stage,"主图_V15/TIFF",paste0(name,".tiff"))
    ggsave(tp,g,width=w,height=h,dpi=dpi,device=ragg::agg_tiff,
           bg="white",compression="lzw")
    res <- system2("/usr/bin/sips",c("-s","format","jpeg","-s","formatOptions","best",
                   "-s","dpiWidth",dpi,"-s","dpiHeight",dpi,shQuote(tp),"--out",shQuote(jp)),
                   stdout=FALSE)
    stopifnot(res==0L)
  } else {
    ggsave(file.path(stage,"supp_figures",paste0(name,".png")),g,width=w,height=h,dpi=max(120,2100/w),
           device=ragg::agg_png,bg="white")
  }
}
block <- function(f, first, last) {
  code <- readLines(f,warn=FALSE)
  a <- which(startsWith(code,first))[1L]; b <- which(startsWith(code,last))[1L]
  stopifnot(is.finite(a),is.finite(b),a<b)
  code[a:(b-1L)]
}
sub_all <- function(lines,changes) {
  for(k in names(changes)) lines <- gsub(k,changes[[k]],lines,fixed=TRUE)
  lines
}
p_small <- function(p) if(p<.001) "p < 0.001" else sprintf("p = %.3f",p)
