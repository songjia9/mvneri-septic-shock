source("修改_1/V15图件更新_20261128/scripts/common.R", local=TRUE)
root <- "修改_1/V15_Fig2_Fig3与S4D_20261128"
stage <- file.path(root,"staging")
pred <- fread(file.path(audit,"Figure_2_S2_predictions.csv"))
n <- fread(file.path(project,"private/MIMIC-IV_posterior.csv"))[,.N,by=display][order(display),N]
names_pheno <- c("Early Declining-then-Rising","Early Rising-then-Declining","Persistent Low",
                 "Rapid Decline","Early Vasopressor Weaning","Gradual Rise")
labels <- setNames(paste0(classes,": ",names_pheno," (n = ",fmt(n),")"),classes)
g2 <- ggplot(pred,aes(t,v,colour=Class))+
  geom_ribbon(aes(ymin=vl,ymax=vh,fill=Class),alpha=.13,colour=NA)+geom_line(linewidth=1.1)+
  scale_colour_manual(values=colors,labels=labels)+scale_fill_manual(values=colors,guide="none")+
  scale_y_log10(breaks=c(.5,1,2,5,10,20,50,100),labels=fmt)+
  scale_x_continuous(breaks=1:12,labels=paste0(seq(0,22,2),"–",seq(2,24,2)," h"))+
  labs(title="Six mVNERi trajectories in MIMIC-IV",x="Time after vasopressor initiation",y="mVNERi",
       colour=NULL)+
  guides(colour=guide_legend(nrow=2,byrow=TRUE))+
  theme_classic(base_family="Helvetica",base_size=14)+
  theme(legend.position="bottom",plot.title=element_text(size=20),axis.text=element_text(colour="#333333"))
export(g2,"Figure_02_trajectories_support",16,8.4,TRUE)
