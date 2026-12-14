piv_component<-function(role,A,m,r,cc,background_variance,cfg) {
 p<-as.integer(cfg$p);A<-sort(as.integer(A));d<-length(A);B<-cfg$B;m<-csj_clip(m,B)
 stopifnot(length(m)==p,is.matrix(cc),identical(dim(cc),rep(as.integer(d),2L)),all(is.finite(cc)))
 cc<-(cc+t(cc))/2;jac<-1-(m[A]/B)^2;location<-B*atanh(m/B)
 base<-student_t_component(A,location,cc/outer(jac,jac),p=p,df=7,covariance_floor=1e-6,covariance_ceiling=4,
  location_bound=1.5*B,inactive_scale=.03,inactive_scale_bounds=c(1e-5,2),name=role)
 phi<-pmax(0,pmin(1,r^4+(1-r^4)*m^4/(.2^4+m^4)))
 s<-.25+.75*phi[A];U0<-base$upper_chol;U<-sweep(U0,2,s,'*')
 stopifnot(all(is.finite(U)),all(diag(U)>=1e-5),all(abs(U)<=2),all(U[lower.tri(U)]==0))
 base$upper_chol<-U;base$scale_matrix<-crossprod(U);base$actual_covariance<-(7/5)*base$scale_matrix
 base$log_det_scale<-2*sum(log(diag(U)))
 variance<-pmax(1e-6,pmin(4,background_variance/(1-(m/B)^2)^2))
 list(role=role,active=A,inactive=setdiff(seq_len(p),A),base=base,center_theta=m,
  background_location_latent=location,background_upper=sqrt((5/7)*variance),coordinate_a=.001+.949*phi,
  rescue_used=TRUE,joint_s=s,joint_pre_activity_upper=U0,joint_original_theta_covariance=cc,
  background_theta_variance_input=background_variance,joint_covariance_status='posterior_bridge_projected_bounded_SPD',
  joint_covariance_fallback_error=NULL)
}
