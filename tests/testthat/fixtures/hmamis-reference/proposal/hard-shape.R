
spike_student_t_component <- function(active,location,covariance,p=length(location),df=7,
 information,family,params,activity_score=rep(0,p),mode=c('hard','soft'),
 spike_weight=.98,grid_size=48L,covariance_floor=1e-8,covariance_ceiling=1,
 location_bound=3.8,inactive_scale_bounds=c(1e-5,2),name='adaptive_spike_t') {
 mode <- match.arg(mode);family <- match.arg(family,c('laplace','rhs'))
 stopifnot(length(information)==p,is.numeric(information),all(is.finite(information)),all(information>0),
  length(activity_score)==p,is.numeric(activity_score),all(is.finite(activity_score)),
  all(activity_score>=0&activity_score<=1),length(spike_weight)==1L,
  is.finite(spike_weight),spike_weight>0,spike_weight<1,df==7,
  grid_size==48L,is.list(params),length(params$B)==1L,params$B>0)
 if(family=='laplace')stopifnot(length(params$rate)==1L,is.finite(params$rate),params$rate>0)
 else stopifnot(length(params$tau)==1L,is.finite(params$tau),params$tau>0,
  length(params$slab)==1L,is.finite(params$slab),params$slab>0)
 floor <- sqrt((df-2)/(df*information))
 r <- if(mode=='soft')activity_score else rep(0,p)
 scales <- floor*(1+3*r)
 # This constructor's inactive scalar scales are discarded by strict_ratio_wrap.
 # Weak working information must not invalidate the retained active block.
 scales <- pmax(inactive_scale_bounds[1L],pmin(inactive_scale_bounds[2L],scales))
 base <- student_t_component(active,location,covariance,p=p,df=df,inactive_scale=scales,
  inactive_prior_weight=0,inactive_location=0,covariance_floor=covariance_floor,
  covariance_ceiling=covariance_ceiling,location_bound=location_bound,
  inactive_scale_bounds=inactive_scale_bounds,name=name)
 list(schema='SPIKE_STUDENT_T_COMPONENT_V1',p=as.integer(p),name=name,
  active=base$active,inactive=base$inactive,df=df,base=base,params=params)
}

spike_student_t_proposal <- function(components,weights,true_prior,defensive=.05,B=4) {
 stopifnot(is.list(components),length(components)>0L,is.numeric(weights),
  length(weights)==length(components),all(is.finite(weights)),all(weights>=0),sum(weights)>0,
  is.numeric(defensive),length(defensive)==1L,is.finite(defensive),defensive>0,defensive<1,
  is.function(true_prior$sample),is.function(true_prior$log_univariate_density),B>0)
 p <- components[[1L]]$p
 stopifnot(all(vapply(components,function(cmp)identical(cmp$schema,'SPIKE_STUDENT_T_COMPONENT_V1')&&
  cmp$p==p&&cmp$params$B==B,logical(1))),true_prior$metadata$dimension==p,
  true_prior$metadata$parameter_bound==B)
 list(schema='SPIKE_STUDENT_T_MIXTURE_V1',variant_id='B_SPIKE98_T02_V1',p=p,B=B,
  components=components,weights=weights/sum(weights),defensive=defensive,true_prior=true_prior,
  expression='q=delta*genuine_prior+(1-delta)*sum_k w_k*t_active_k*product_j(.98 fixed_work_spike_j+.02 t_j)',
  target_changed=FALSE,prior_role='True target prior only in defense/target/Eq11; finite RHS48 only in q',
  domain_protocol='All R^p draws retained; target=0 outside [-B,B]^p; no rejection, clamp or hidden redraw')
}
