# Reference-only definitions used by the source regression tests.

piv_fixed_geometry<-function(ctx,cfg) {
 old<-ctx$work$state$posterior_complete_geometry_v1
 if(is.list(old))return(old)
 fixed<-csj_fixed_ranks(ctx,cfg);g<-hs_fixed_geometry(ctx,cfg)
 h0<-if(cfg$model%in%c('logistic','logisticIV')).5 else 0
 m0<-colMeans(ctx$work$V*(as.numeric(ctx$work$y)-h0))
 u<-drop(crossprod(g$G,m0/g$D));ridge<-g$ridge
 core<-sort(utils::head(fixed$ranked_coordinates,6L))
 PC<-g$P[,core,drop=FALSE]
 Q<-chol2inv(chol(g$P[core,core,drop=FALSE]+diag(ridge,length(core))))
 cu<-u-drop(PC%*%Q%*%u[core])
 cv<-pmax(diag(g$P)-rowSums((PC%*%Q)*PC),ridge)
 conditional<-abs(cu)/sqrt(cv);rank<-as.integer(order(-conditional,seq_len(cfg$p)))
 supplement<-utils::head(rank[!rank%in%core],3L)
 A<-sort(c(core,supplement));old12<-sort(utils::head(fixed$ranked_coordinates,12L))
 stopifnot(cfg$p>=12L,length(A)==9L,!anyDuplicated(A),length(union(old12,A))<=15L)
 z<-list(schema='FIXED_NINE_MARGINAL_SIX_CONDITIONAL_THREE',model=cfg$model,n=cfg$n,p=cfg$p,r=cfg$r,nu=cfg$nu,
  marginal_rank=fixed$ranked_coordinates,marginal_score=fixed$zero_moment_standardized_gradient,
  conditional_rank=rank,conditional_score=conditional,projection_ridge=ridge,
  marginal_core6=core,conditional_supplement3=as.integer(supplement),complete9=A,old12=old12,
  pool_coordinates=sort(union(old12,A)),truth_used=FALSE,RNG_used=FALSE,target_calls=0L,
  definition='zero marginal top6 union conditional residual top3 outside core; fixed full-r geometry; canonical index ties')
 ctx$work$state$posterior_complete_geometry_v1<-z;z
}

piv_complete_anchor<-function(ctx,cfg,r,stage,last_batch,last_estimate,
                             initial_center=numeric(cfg$p)) {
 fixed<-piv_fixed_geometry(ctx,cfg);A<-fixed$complete9;p<-as.integer(cfg$p)
 raw<-if(stage==0L)numeric(p)else reference_hard_work_anchor(ctx,cfg)
 zz<-NULL
 if(stage==0L)m<-initial_center else {
  zz<-tryCatch(reference_hard_blockfit_calibrate(ctx,cfg,raw,A),error=function(e)e)
  good<-is.list(zz)&&!inherits(zz,'error')&&length(zz$selected_center)==p&&all(is.finite(zz$selected_center))
  if(good)m<-csj_clip(zz$selected_center)else{m<-numeric(p);m[A]<-raw[A]}
 }
 geometry<-tryCatch(reference_hard_geometry(ctx,cfg,raw),error=function(e)e)
 cc<-if(inherits(geometry,'error'))geometry else tryCatch(
  reference_hard_covariance(A,geometry,cfg,last_batch,last_estimate)$value,error=function(e)e)
 ok<-is.matrix(cc)&&identical(dim(cc),c(9L,9L))&&all(is.finite(cc))&&all(diag(cc)>0)
 if(!ok)cc<-diag(.01,9L)
 z<-piv_component('NINE_COORDINATE_ANCHOR',A,m,r,cc,rep(.01,p),cfg)
 z$complete_calibration<-if(inherits(zz,'error'))list(status='prescribed_masked_raw_fallback',error=conditionMessage(zz))else zz
 z
}

