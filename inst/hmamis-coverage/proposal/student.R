
student_t_project_covariance<-function(covariance,dimension,floor=1e-8,ceiling=1) {
 stopifnot(length(dimension)==1L,dimension>=0L,dimension==as.integer(dimension),
  floor>0,is.finite(floor),ceiling>=floor,is.finite(ceiling))
 if(dimension==0L)return(list(value=matrix(numeric(),0L,0L),
  original_eigenvalues=numeric(),eigenvalues=numeric(),projected=FALSE,floor=floor,ceiling=ceiling))
 stopifnot(is.matrix(covariance),is.numeric(covariance),
  identical(dim(covariance),c(as.integer(dimension),as.integer(dimension))),all(is.finite(covariance)))
 symmetric<-(covariance+t(covariance))/2
 eigen<-eigen(symmetric,symmetric=TRUE)
 values<-pmax(floor,pmin(ceiling,eigen$values))
 value<-tcrossprod(sweep(eigen$vectors,2,sqrt(values),'*'))
 list(value=value,original_eigenvalues=eigen$values,eigenvalues=values,
  projected=any(values!=eigen$values)||!isTRUE(all.equal(covariance,symmetric)),
  floor=floor,ceiling=ceiling)
}

student_t_component<-function(active,location,covariance,p=length(location),df=7,
 inactive_scale=.03,inactive_prior_weight=0,inactive_location=0,
 covariance_floor=1e-8,covariance_ceiling=1,location_bound=3.8,
 inactive_scale_bounds=c(1e-5,2),name='adaptive_t') {
 stopifnot(is.numeric(location),length(location)==p,p>=1L,p==as.integer(p),all(is.finite(location)),
  is.numeric(active),!anyDuplicated(active),all(active==as.integer(active)),all(active%in%seq_len(p)),
  is.numeric(df),length(df)==1L,is.finite(df),df>2,
  length(location_bound)==1L,is.finite(location_bound),location_bound>0,
  length(inactive_scale_bounds)==2L,all(is.finite(inactive_scale_bounds)),
  inactive_scale_bounds[1L]>0,inactive_scale_bounds[2L]>=inactive_scale_bounds[1L])
 expand<-function(x){stopifnot(is.numeric(x),length(x)%in%c(1L,p),all(is.finite(x)));rep_len(x,p)}
 inactive_scale<-expand(inactive_scale);inactive_location<-expand(inactive_location)
 inactive_prior_weight<-expand(inactive_prior_weight)
 stopifnot(all(inactive_scale>=inactive_scale_bounds[1L]&inactive_scale<=inactive_scale_bounds[2L]),
  all(abs(inactive_location)<=location_bound),all(inactive_prior_weight>=0&inactive_prior_weight<=1))
 active<-as.integer(active);inactive<-setdiff(seq_len(p),active);d<-length(active)
 regularized<-student_t_project_covariance(covariance,d,covariance_floor,covariance_ceiling)
 projected_location<-pmax(-location_bound,pmin(location_bound,location[active]))
 # covariance means actual covariance. Scale S=(df-2)/df * covariance.
 scale_matrix<-regularized$value*((df-2)/df)
 upper_chol<-if(d)chol(scale_matrix)else matrix(numeric(),0L,0L)
 list(schema='STUDENT_T_COMPONENT_V1',p=as.integer(p),name=name,
  active=active,inactive=inactive,df=df,location=projected_location,
  requested_active_location=location[active],location_projected=any(location[active]!=projected_location),
  location_bound=location_bound,actual_covariance=regularized$value,scale_matrix=scale_matrix,
  upper_chol=upper_chol,log_det_scale=if(d)2*sum(log(diag(upper_chol)))else 0,
  covariance_regularization=regularized,inactive_location=inactive_location,
  inactive_scale=inactive_scale,inactive_prior_weight=inactive_prior_weight,
  inactive_scale_bounds=inactive_scale_bounds,
  inactive_distribution='independent [pi_j * genuine bounded prior_j + (1-pi_j) * untruncated univariate Student-t]',
  parameter_projection_scope='Location/covariance parameters only; no proposed theta is clamped or rejected')
}
