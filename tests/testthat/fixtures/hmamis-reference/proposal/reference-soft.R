# Reference-only definitions used by the source regression tests.

csj_fixed_ranks<-function(ctx,cfg) {
 old<-ctx$work$state$csj_fixed_ranks_v1
 if(is.list(old))return(old)
 g<-hs_fixed_geometry(ctx,cfg);h0<-if(cfg$model%in%c('logistic','logisticIV')).5 else 0
 m0<-colMeans(ctx$work$V*(as.numeric(ctx$work$y)-h0))
 b<-abs(drop(crossprod(g$G,m0/g$D)))/sqrt(pmax(diag(g$P),1e-30))
 stopifnot(length(b)==cfg$p,all(is.finite(b)))
 z<-list(schema='DATA_FIXED_ZERO_MOMENT_RANKS_V1',ranked_coordinates=as.integer(order(-b,seq_len(cfg$p))),
  zero_moment_standardized_gradient=b,all_r=as.integer(cfg$r),model=cfg$model,n=cfg$n,p=cfg$p,
  definition='abs(G0^T D0^-1 gbar0)/sqrt(diag(G0^T D0^-1 G0)); Data fixed; canonical index ties',
  posterior_activity_threshold_used=FALSE,truth_used=FALSE,target_calls=0L)
 ctx$work$state$csj_fixed_ranks_v1<-z;z
}

csj_make_q<-function(score,mode,center,work_active,ctx,cfg,last_batch=NULL,last_estimate=NULL,stage=0L) {
 stopifnot(identical(mode,'soft'),cfg$prior=='RHS',cfg$B==4,length(score)==cfg$p,
  all(is.finite(score)),all(score>=0&score<=1),is.function(ctx$prior$sample))
 p<-as.integer(cfg$p);r<-as.numeric(score);fixed<-csj_fixed_ranks(ctx,cfg)
 ordinary<-if(stage==0L)as.numeric(center)else if(!is.null(last_estimate)&&isTRUE(last_estimate$valid))
  as.numeric(last_estimate$ordinarymean)else as.numeric(center)
 ordinary<-csj_clip(ordinary);raw<-if(stage==0L)numeric(p)else reference_hard_work_anchor(ctx,cfg)
 locations<-list(ordinary=ordinary,raw_work=if(stage==0L)ordinary else raw);calibrations<-list()
 for(k in c(6L,9L,12L)) {
  A<-sort(utils::head(fixed$ranked_coordinates,min(k,p)))
  if(stage==0L){m<-ordinary;zz<-NULL}else {
   zz<-tryCatch(reference_hard_blockfit_calibrate(ctx,cfg,raw,A),error=function(e)e)
   good<-is.list(zz)&&!inherits(zz,'error')&&length(zz$selected_center)==p&&all(is.finite(zz$selected_center))
   if(good)m<-csj_clip(zz$selected_center)else{m<-numeric(p);m[A]<-raw[A]}
  }
  locations[[paste0('GN_fixed',k)]]<-m
  calibrations[[paste0('GN_fixed',k)]]<-if(inherits(zz,'error'))list(
   status='prescribed_masked_raw_fallback',error=conditionMessage(zz),block=A)else zz
 }
 geometry<-tryCatch(reference_hard_geometry(ctx,cfg,raw),error=function(e)e)
 sizes<-c(12L,12L,6L,9L,12L)
 components<-lapply(seq_along(locations),function(h) {
  m<-csj_clip(locations[[h]]);d<-min(sizes[h],p)
  A<-sort(utils::head(fixed$ranked_coordinates,d));I<-setdiff(seq_len(p),A)
  cc<-if(inherits(geometry,'error'))geometry else tryCatch(
   reference_hard_covariance(A,geometry,cfg,last_batch,last_estimate)$value,error=function(e)e)
  cov_ok<-is.matrix(cc)&&identical(dim(cc),rep(as.integer(d),2L))&&all(is.finite(cc))&&all(diag(cc)>0)
  cov_error<-if(inherits(cc,'error'))conditionMessage(cc)else NULL
  if(!cov_ok)cc<-diag(.01,d)
  jac<-1-(m[A]/4)^2
  latent_covariance<-cc/outer(jac,jac)
  latent_location<-4*atanh(m/4)
  base<-student_t_component(A,latent_location,latent_covariance,p=p,df=7,
   covariance_floor=1e-6,covariance_ceiling=4,location_bound=6,
   inactive_scale=.03,inactive_scale_bounds=c(1e-5,2),name=names(locations)[h])
  u<-m^4/(.2^4+m^4);phi<-pmax(0,pmin(1,r^4+(1-r^4)*u))
  s<-.25+.75*phi[A];U0<-base$upper_chol;U<-sweep(U0,2,s,'*')
  stopifnot(all(is.finite(U)),all(diag(U)>=1e-5),all(abs(U)<=2),all(U[lower.tri(U)]==0))
  base$upper_chol<-U;base$scale_matrix<-crossprod(U)
  base$actual_covariance<-(7/5)*base$scale_matrix
  base$log_det_scale<-2*sum(log(diag(U)))
  bgphi<-if(h==1L)r^4 else phi;a<-.001+.949*bgphi
  theta_variance<-rep(.01,p)
  scalar_latent_variance<-pmax(1e-6,pmin(4,theta_variance/(1-(m/4)^2)^2))
  list(role=names(locations)[h],active=A,inactive=I,base=base,center_theta=m,
   background_location_latent=latent_location,background_upper=sqrt((5/7)*scalar_latent_variance),
   coordinate_a=a,rescue_used=h!=1L,joint_s=s,joint_pre_activity_upper=U0,
   joint_covariance_status=if(cov_ok)'original_full_covariance_retained'else'prescribed_diagonal_point01_fallback',
   joint_covariance_fallback_error=cov_error,
   joint_original_theta_covariance=cc,joint_scale_role='actual U=projected original U times diag(s); latent S=U^T U; latent covariance=7/5 S',
   background_scale_role='actual scalar latent Student SCALE root; scalar covariance=7/5 Uj^2')
 })
 stopifnot(length(components)==5L,all(vapply(components,function(c)all(c$coordinate_a>=.001&c$coordinate_a<=.95),logical(1))))
 list(schema='SOFT_CONTINUOUS_JOINT',p=p,B=4,df=7L,
  category_weights=c(.05,rep(.95*.2,5L)),defensive=.05,activity_r=r,components=components,
  true_prior=ctx$prior,variant_id='SOFT_JOINT_WITH_PRIOR_BACKGROUND',
  hs_metadata=list(stage=as.integer(stage),prior='RHS',update_mode='soft',activity=r,
   diagnostic_activity_A=which(r>.5),actual_activity_threshold_used=FALSE,
   theoretical_active=integer(),theoretical_active_dimension=NA_integer_,
   fixed_joint_dimensions=vapply(components,function(z)length(z$active),integer(1)),
   data_fixed_geometry=fixed,center_calibrations=calibrations,all_p_stochastic=TRUE,all_r=cfg$r,
   family_retains_joint_correlation=TRUE,joint_scale_rule='U_actual=U_original*diag(.25+.75*phi)',
   phi_rule='r^4+(1-r^4)*m_theta^4/(.2^4+m_theta^4)',
   actual_U_compact=list(positive_diagonal_floor=1e-5,entry_absolute_upper=2,maximum_dimension=12),
   all_first_proposal_centers_zero=stage!=0L||all(vapply(locations,function(z)all(z==0),logical(1))),
   background_joint_chisq_law='one shared chi7 per joint point; independent scalar chi7 outside block',
   target_unchanged=TRUE,prior_unchanged=TRUE,new_target_calls=0L,RNG_used_in_builder=FALSE))
}

csj_work_update<-function(ctx,cfg,batch,preliminary,score,center,active,stage) {
 stopifnot(isTRUE(preliminary$valid),stage>ctx$work$state$last_stage)
 fixed<-csj_fixed_ranks(ctx,cfg);A<-sort(utils::head(fixed$ranked_coordinates,min(12L,cfg$p)))
 before<-csj_clip(ctx$work$state$theta_work)
 zz<-tryCatch(reference_hard_blockfit_calibrate(ctx,cfg,before,A),error=function(e)e)
 ok<-is.list(zz)&&!inherits(zz,'error')&&length(zz$selected_center)==cfg$p&&all(is.finite(zz$selected_center))
 after<-if(ok)csj_clip(zz$selected_center)else before
 next_center<-csj_clip(.75*after+.25*preliminary$ordinarymean)
 ctx$work$state$theta_work<-after;ctx$work$state$last_stage<-as.integer(stage)
 ctx$work$state$updates<-as.integer(ctx$work$state$updates+1L)
 list(score=as.numeric(score),center=next_center,active=as.integer(A))
}

