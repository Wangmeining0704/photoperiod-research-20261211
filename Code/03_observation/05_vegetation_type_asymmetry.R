source("Code/project/observation_config.R")
source("Code/utils/common.R")
source("Code/utils/paper_panels.R")
out <- "Results/03_observation"
curves <- fread(file.path(out,"T02_global_seasonal_curves.csv"))[n_sites>=cfg$min_curve_sites]
decline <- fread(file.path(out,"T05_autumn_decline_site_level.csv"))
eos <- fread(file.path(out,"T10_eos_site_level.csv"))
stopifnot(!anyDuplicated(decline$site),!anyDuplicated(eos$site))

summarize_pft <- function(d, variable, metric_name) {
  z <- d[is.finite(get(variable)), {
    x <- get(variable)
    ci <- bootstrap_median(x,n=2000L,seed=20261208L)
    .(n_sites=.N,median=ci["mid"],CI95_lo=ci["lo"],CI95_hi=ci["hi"])
  }, by=IGBP]
  z[,metric:=metric_name]
  z[]
}
pft <- rbindlist(list(summarize_pft(decline,"I_D","autumn_decline_contrast"),
                      summarize_pft(eos,"delta_EOS_WC","EOS_ET_minus_GPP")))
write_table(pft,file.path(out,"T15_observed_asymmetry_by_vegetation_type.csv"))
curves[,local_day:=bin*10+5]
theme_fig <- paper_theme()+theme(text=element_text(family="sans",size=9),
  panel.grid=element_blank(),plot.tag=element_text(face="bold"),
  legend.position="top",plot.margin=margin(7,8,7,8))

p1 <- ggplot(curves,aes(local_day,median,colour=variable,fill=variable))+
  annotate("rect",xmin=244,xmax=335,ymin=-Inf,ymax=Inf,alpha=.06)+
  geom_ribbon(aes(ymin=CI95_lo,ymax=CI95_hi),alpha=.13,colour=NA)+geom_line(linewidth=.7)+
  scale_colour_manual(values=cfg$colors)+scale_fill_manual(values=cfg$colors,guide="none")+
  scale_x_continuous(breaks=c(15,74,135,196,258,319),labels=c(1,3,5,7,9,11))+
  coord_cartesian(xlim=c(1,366))+labs(tag="a",x="Local seasonal month",y="Normalized flux / LAI")+theme_fig

p2 <- ggplot(decline,aes(D_ET*100,D_GPP*100))+
  geom_abline(slope=1,intercept=0,linetype=2,linewidth=.4)+geom_point(size=1.5,alpha=.65)+
  coord_equal()+labs(tag="b",x="Autumn ET decline (%)",y="Autumn GPP decline (%)")+theme_fig
major <- decline[,.N,by=IGBP][N>=5,IGBP]
x <- copy(decline[IGBP%chin%major])

p3 <- ggplot(x,aes(reorder(IGBP,I_D,median),I_D*100))+
  geom_hline(yintercept=0,linetype=2,linewidth=.4)+geom_boxplot(width=.55,outlier.shape=NA)+
  geom_point(position=position_jitter(width=.12,height=0,seed=20261208L),size=1.1,alpha=.55)+
  labs(tag="c",x="Vegetation type (at least five sites)",y="Decline contrast (pp)")+theme_fig

p4 <- ggplot(eos,aes(abs(lat),delta_EOS_WC))+
  geom_hline(yintercept=0,linetype=2,linewidth=.4)+geom_point(size=1.5,alpha=.65)+
  labs(tag="d",x="Absolute latitude (°)",y=expression(EOS[ET]-EOS[GPP]~"(days)"))+theme_fig

save_manuscript(list(p1,p2,p3,p4),file.path(out,"Figure1_observed_carbon_water_asymmetry"),ncol=2,width=8.4,height=6.0)
