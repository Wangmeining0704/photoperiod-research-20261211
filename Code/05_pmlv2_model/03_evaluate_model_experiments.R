source("Code/project/model_config.R")
source("Code/utils/common.R")
out <- model_cfg$out
plan <- fread(file.path(out,"T01_model_site_years.csv"))
st <- fread(file.path(out,"T04_model_run_status.csv"))
d <- fread(file.path(out,"T05_daily_validation.csv"))
stopifnot(all(st$status=="completed"),!anyDuplicated(st$site),
  setequal(st$site,plan[split>0,unique(site)]),setequal(st$site,unique(d$site)))
expected <- fread(file.path(out,"T02_calibration_validation_dates.csv"))[split==2,.(site,date)]
stopifnot(!anyDuplicated(d[,.(site,date)]),nrow(expected)==nrow(d),
  nrow(merge(expected,d[,.(site,date)],by=c("site","date")))==nrow(d))
mods <- c("M0","M1","M2");allmods <- c("obs",mods)
vars <- as.vector(outer(c("GPP","ET"),allmods,paste,sep="_"))
stopifnot(all(vars%in%names(d)),all(Reduce(`&`,lapply(d[,..vars],function(x)is.finite(x)&x>=0))))


asym <- d[,{
  e<-local_month==9L;l<-local_month==11L;z<-as.matrix(.SD)
  if(sum(e)>=cfg$min_window_days&&sum(l)>=cfg$min_window_days){
    peak<-apply(z,2,quantile,.90,names=FALSE);start<-colMeans(z[e,,drop=FALSE])
    if(all(peak>0&start>cfg$min_peak_fraction*peak)){
      dd<-1-colMeans(z[l,,drop=FALSE])/start
      as.list(setNames(sapply(allmods,function(m)dd[paste0("GPP_",m)]-dd[paste0("ET_",m)]),paste0("ID_",allmods)))
    }
  }
},by=.(site,season_year),.SDcols=vars]
stopifnot(nrow(asym)>0L,!anyDuplicated(asym[,.(site,season_year)]))
write_table(asym,file.path(out,"T08_autumn_asymmetry_by_site_year.csv"))


h <- copy(d);h[,`:=`(LAI90=qsafe(LAI),GPP90=qsafe(GPP_obs)),by=.(site,season_year)]
h <- h[local_month%in%9:11 & LAI90>0 & GPP90>0 & LAI>=.7*LAI90 & GPP_obs<=.5*GPP90]
if(nrow(h)){
  hy<-h[,.(n=.N,M0=mean(GPP_M0-GPP_obs),M1=mean(GPP_M1-GPP_obs),M2=mean(GPP_M2-GPP_obs)),by=.(site,season_year)]
  write_table(hy,file.path(out,"T13_high_LAI_GPP_bias.csv"))
}

cat("Validated ", uniqueN(d$site), " sites; ",
    nrow(asym), " denominator-valid site-years.\n", sep="")
