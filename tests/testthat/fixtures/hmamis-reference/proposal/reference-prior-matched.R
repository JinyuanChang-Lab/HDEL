# Reference-only definitions used by the source regression tests.

strict_ratio_wrap <- function(q,cfg) {
 stopifnot(identical(q$schema,'SPIKE_STUDENT_T_MIXTURE_V1'),q$B==4,q$defensive==.05,
  length(q$components)==length(q$weights),all(q$weights>0),abs(sum(q$weights)-1)<1e-12)
 before<-q$hs_metadata
 parts<-lapply(q$components,function(cmp) {
  b<-cmp$base;A<-cmp$active;d<-length(A);mu<-as.numeric(b$location)
  stopifnot(length(mu)==d,all(abs(mu)<=3.5+1e-12))
  jac<-1-(mu/q$B)^2
  location<-numeric(q$p);location[A]<-q$B*atanh(mu/q$B)
  cov<-if(d)b$actual_covariance/outer(jac,jac)else matrix(numeric(),0L,0L)
  active<-student_t_component(A,location,cov,p=q$p,df=7,inactive_scale=.03,
   covariance_floor=1e-6,covariance_ceiling=4,location_bound=6,
   inactive_scale_bounds=c(1e-5,2),name=b$name)
  list(schema='STRICT_ACTIVE_T_PRIOR_BACKGROUND_COMPONENT_V1',p=q$p,
   active=A,base=active,theta_location=mu,theta_covariance=b$actual_covariance,
   role='active pushed-forward joint t7; every inactive theta is the genuine bounded RHS marginal')
 })
 out<-list(schema='STRICT_PRIOR_MATCHED_ACTIVE_T_V1',p=q$p,B=q$B,
  components=parts,weights=q$weights,defensive=q$defensive,
  category_weights=c(q$defensive,(1-q$defensive)*q$weights),true_prior=q$true_prior,
  hs_metadata=before,variant_id='STRICT_PRIOR_MATCHED_ACTIVE_T_RATIO_V1',
  theta_target_or_prior_changed=FALSE,
  density_identity='q=pi0*(c0+sum_h ch*tpush_A/pi0_A)/sum(c); c is the exact stored full category vector',
  numerator_identity='rho/q=K/D; full-p prior cancels analytically, not numerically',
  background='all inactive theta coordinates are independently sampled from the original bounded RHS prior',
  density_parameter_bounds=list(latent_location=6,latent_covariance=c(1e-6,4),df=7),
  numerical_backend='validated ball arithmetic for D and selected-signal prior factors',
  category_probability_scope='The same stored full vector is supplied to sample.int and normalized jointly with outward rounding; nominal defense .05, proved floor .04.',
  domain_protocol='All theta are random in original box; no truncation of model dimension, clamping or hidden redraw')
 out$hs_metadata$actual_proposal_family<-out$variant_id
 out$hs_metadata$actual_background<-out$background
 out$hs_metadata$old_working_finite48_spike_is_not_in_this_q<-TRUE
 out
}

