# Plot only; run in RStudio with the saved logistic estimates.
stopifnot(Sys.getenv('RSTUDIO')=='1')
library(ggplot2);library(data.table);library(grid);library(gridExtra)
O<-'/path/to/VNERi/Manuscript_results_20261029'
z4<-fread(file.path(O,'audit/figure4_logistic/figure4_OR_data.csv'))
db4<-c('MIMIC-IV v3.1','eICU-CRD v2.0','HiRID v1.1.1')
cc4<-setNames(c('#1D6185','#C73828','#2A8B70'),db4);ss4<-setNames(c(17,16,15),db4)
stopifnot(nrow(z4)==90,all(z4[class=='C5',OR]==1),all(is.finite(z4$lower)),all(is.finite(z4$upper)))
xlo4<-if(min(z4$lower)>=.04).04 else 10^floor(log10(min(z4$lower)))
xhi4<-if(max(z4$upper)<=60)60 else 10^ceiling(log10(max(z4$upper)))
br4<-c(.01,.05,.2,1,5,20,50,100,200,500);br4<-br4[br4>=xlo4 & br4<=xhi4]
panel4<-function(ep,md,left=FALSE){
 d<-copy(z4[outcome==ep & model==md & class!='C5']);d[,database:=factor(database,levels=db4)];d[,centre:=6-match(class,c('C1','C2','C3','C4','C6'))]
 off<-if(ep=='icu')c(.23,0,-.23)else c(.17,-.17,NA_real_);d[,yy:=centre+off[as.integer(database)]]
 d[,txt:=ifelse(class=='C5','1.00 (Reference)',sprintf('%.2f (%.2f-%.2f)',OR,lower,upper))]
 base4<-theme_classic(base_size=12,base_family='Helvetica')+theme(legend.position='none',axis.title=element_blank(),axis.text=element_text(colour='black'),axis.text.y=element_text(size=14,face='bold',colour='black'),axis.ticks.y=element_blank(),axis.line.y=element_blank(),plot.margin=margin(5,3,5,if(left)7 else 2))
 p<-ggplot(d,aes(OR,yy,colour=database,shape=database))+geom_hline(yintercept=d$yy,colour='#ECECEC',linewidth=.3)+geom_vline(xintercept=1,linetype='dashed',colour='#555555',linewidth=.55)+geom_errorbar(aes(xmin=lower,xmax=upper),orientation='y',width=.13,linewidth=.7)+geom_point(size=2.7)+scale_colour_manual(values=cc4)+scale_shape_manual(values=ss4)+scale_x_log10(limits=c(xlo4,xhi4),breaks=br4,labels=as.character(br4),expand=c(0,0))+scale_y_continuous(limits=c(.5,5.5),breaks=5:1,labels=c('C1','C2','C3','C4','C6'),expand=c(0,0))+base4
 if(!left)p<-p+theme(axis.text.y=element_blank())
 q<-ggplot(d,aes(.03,yy,label=txt))+geom_hline(yintercept=d$yy,colour='#ECECEC',linewidth=.3)+geom_text(hjust=0,size=3.25,family='Helvetica',colour='black')+scale_x_continuous(limits=c(0,1),expand=c(0,0))+scale_y_continuous(limits=c(.5,5.5),expand=c(0,0))+theme_void()+theme(plot.margin=margin(5,4,5,0))
 pg<-ggplotGrob(p);qg<-ggplotGrob(q);hh<-unit.pmax(pg$heights,qg$heights);pg$heights<-hh;qg$heights<-hh
 arrangeGrob(pg,qg,nrow=1,widths=c(if(left)3.25 else 2.9,1.65))
}
strip4<-function(label,rot=0)grobTree(rectGrob(width=if(rot==0).97 else 1,height=if(rot==0)1 else .97,gp=gpar(fill='#333333',col=NA)),textGrob(label,rot=rot,gp=gpar(col='white',fontsize=14,fontface='bold',fontfamily='Helvetica')))
gs4<-list();for(k in 1:3)gs4[[length(gs4)+1]]<-strip4(paste('Model',k));gs4[[4]]<-nullGrob()
for(ep in c('icu','hospital')){for(k in 1:3)gs4[[length(gs4)+1]]<-panel4(ep,paste0('Model',k),k==1);gs4[[length(gs4)+1]]<-strip4(if(ep=='icu')'ICU mortality'else'Hospital mortality',270)}
body4<-arrangeGrob(grobs=gs4,ncol=4,nrow=3,widths=c(1.08,1,1,.075),heights=c(.38,4.7,4.7),padding=unit(0,'pt'))
legend4<-grobTree();for(k in 1:3){xx<-c(.20,.47,.74)[k];legend4<-gList(legend4,segmentsGrob(xx-.025,.5,xx+.005,.5,gp=gpar(col=cc4[k],lwd=1.6)),pointsGrob(xx-.01,.5,pch=ss4[k],size=unit(2.8,'mm'),gp=gpar(col=cc4[k],fill=cc4[k])),textGrob(db4[k],xx+.02,.5,just='left',gp=gpar(fontsize=12,fontfamily='Helvetica')))}
legend4<-do.call(grobTree,as.list(legend4))
title4<-textGrob('Logistic Regression: mVNERi Trajectory Class and Mortality (Reference: C5)',x=unit(.01,'npc'),just='left',gp=gpar(fontfamily='Helvetica',fontsize=18,fontface='bold',col='black'))
p4<-arrangeGrob(title4,body4,textGrob('Odds ratio (log scale)',gp=gpar(fontfamily='Helvetica',fontsize=14,fontface='bold')),legend4,ncol=1,heights=c(.45,9.33,.35,.4),padding=unit(0,'pt'))
ggsave(file.path(O,'main/figures/Figure_4_logistic_forest.pdf'),p4,device=grDevices::pdf,width=17,height=11,bg='white')
ggsave(file.path(O,'main/figures/Figure_4_logistic_forest.png'),p4,device=ragg::agg_png,width=17,height=11,dpi=300,bg='white')
grid.newpage();grid.draw(p4)
writeLines(c(paste('RSTUDIO=',Sys.getenv('RSTUDIO')),as.character(Sys.time())),file.path(O,'audit/figure4_logistic/plot_receipt.txt'))
cat('FIGURE4 OR FOREST COMPLETE\n')
