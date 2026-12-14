source("Code/project/model_config.R")
source("Code/utils/common.R")
source("Code/02_site_selection/01_screen_sites.R")

if (file.exists(file.path(model_cfg$out,"settings.csv")))
  stop("Already prepared: ",model_cfg$out,
       ". Continue the same experiment, or create a new project copy for changed settings.")
d <- load_observations()
required <- c("prcp","Rns","Rnl","U2","Pa","Ca","PC","dayl")
if (length(setdiff(required,names(d))))
  stop("Missing forcing: ",paste(setdiff(required,names(d)),collapse=", "))
for (v in required) {
  if (!is.numeric(d[[v]])) stop("Forcing column is not numeric: ",v)
}
selection <- screen_sites(d, outdir=file.path(model_cfg$out,"observation_screen"))
e <- selection[eligible_core == TRUE, .(site, season_year, IGBP, lat)]
d[, eligible := FALSE]
d[e, on=.(site,season_year), eligible:=TRUE]
d[, `:=`(GPP_obs=GPP_use, ET_obs=ET_use, LAI=LAI_use, Tavg=Tavg_use,
         Rs=Rs_use, VPD=VPD_use, Prcp=fifelse(is.finite(prcp)&prcp>=0,prcp,NA_real_),
         Rn_raw=Rns+Rnl)]
d[, Rn:=if (model_cfg$rn_clip) pmax(Rn_raw,0) else Rn_raw]
vars <- c("Tavg","Rs","Rn","VPD","Prcp","U2","Pa","Ca","LAI","PC","dayl")
stopifnot(all(vars %in% names(d)))
ok <- Reduce(`&`,lapply(d[,..vars],is.finite))

q <- d[ok & !duplicate_date & Rs>0 & U2>0 & Pa>0 & Ca>0 &
       PC>=0 & PC<=1+1e-8 & dayl>=0 & dayl<=24]
q[, PC:=pmin(PC,1)]
setorder(q,site,date)
q[, segment:=cumsum(c(TRUE,diff(as.integer(date))!=1L)),by=site]
q[, segment_age:=seq_len(.N),by=.(site,segment)]
q[, eval:=eligible & is.finite(GPP_obs) & is.finite(ET_obs) & segment_age>=model_cfg$history_days]

y <- q[eval==TRUE,.(n_model_days=.N,n_early=sum(local_month==9L),n_late=sum(local_month==11L)),by=.(site,season_year)]
y <- merge(e,y,by=c("site","season_year"),all.x=TRUE,sort=FALSE)
for (v in c("n_model_days","n_early","n_late")) set(y,which(is.na(y[[v]])),v,0L)
y[, eligible_model:=n_model_days>=model_cfg$min_days & n_early>=model_cfg$min_autumn_month & n_late>=model_cfg$min_autumn_month]
y[, n_eligible_years:=sum(eligible_model),by=site]
y[, reason:=fcase(n_model_days<model_cfg$min_days,"insufficient_model_days",
                  n_early<model_cfg$min_autumn_month|n_late<model_cfg$min_autumn_month,"insufficient_autumn_days",
                  n_eligible_years<model_cfg$min_years,"too_few_years",default="included")]
setorder(y,site,season_year)
y[, split:=0L]
y[reason=="included",split:={ntrain<-min(.N-1L,max(2L,floor(2*.N/3)));ifelse(seq_len(.N)<=ntrain,1L,2L)},by=site]
write_table(y,file.path(model_cfg$out,"T01_model_site_years.csv"))
q <- q[site %chin% y[split>0,unique(site)]]
q[, split:=0L];q[y,on=.(site,season_year),split:=i.split];q[eval==FALSE,split:=0L]
keep <- c("site","date","season_year","local_month","IGBP","lat","segment","segment_age","split","GPP_obs","ET_obs","Rn_raw",vars)
stopifnot(!anyDuplicated(q[,.(site,date)]),nrow(q)>0L)
write_table(q[,..keep],file.path(model_cfg$out,"forcing.csv"))
write_table(q[,.(site,date,season_year,local_month,split)],file.path(model_cfg$out,"T02_calibration_validation_dates.csv"))
write_table(data.table(history_days=model_cfg$history_days,maxn=model_cfg$maxn,
  seed=model_cfg$seed,rn_clip=model_cfg$rn_clip,
  k_M1=model_cfg$k_M1,k_M2=model_cfg$k_M2,
  min_autumn_days=model_cfg$min_autumn_days,min_active_days=model_cfg$min_active_days,min_delta_GPP=model_cfg$min_delta_GPP,
  config_md5=unname(tools::md5sum("Code/project/model_config.R")),
  observation_config_md5=unname(tools::md5sum("Code/project/observation_config.R")),
  forcing_source=normalizePath(cfg$data_file),forcing_md5=unname(tools::md5sum(cfg$data_file)),
  lat_min=cfg$lat_min,min_coverage=cfg$min_coverage,min_days=model_cfg$min_days,
  min_years=model_cfg$min_years,min_autumn_month=model_cfg$min_autumn_month),
  file.path(model_cfg$out,"settings.csv"))
cat("Prepared",uniqueN(q$site),"sites;",nrow(y[split>0]),"site-years;",
    sum(q$split==1L),"training and",sum(q$split==2L),"validation dates\n")

