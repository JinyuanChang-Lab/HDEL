strict_ratio_schema <- function(q) identical(q$schema,'STRICT_PRIOR_MATCHED_ACTIVE_T_V1')

strict_ratio_sample <- function(q,N,compute_logq=FALSE) {
 stopifnot(strict_ratio_schema(q),N>=1L,N==as.integer(N),!compute_logq)
 N<-as.integer(N);H<-length(q$components)
 label<-sample.int(H+1L,N,replace=TRUE,
  prob=q$category_weights)-1L
 theta<-q$true_prior$sample(N)
 roundtrip<-0
 for(h in seq_len(H))if(any(label==h)) {
  at<-which(label==h);b<-q$components[[h]]$base;A<-b$active;d<-length(A)
  if(d) {
   Z<-matrix(stats::rnorm(d*length(at)),d,length(at))
   common<-sqrt(stats::rchisq(length(at),df=b$df)/b$df)
   z<-sweep(t(b$upper_chol)%*%Z,2,common,'/')
   z<-sweep(z,1,b$location,'+')
   x<-q$B*tanh(z/q$B)
   if(any(!is.finite(x))||any(abs(x)>=q$B))
    return(list(valid=FALSE,reason='active_tanh_saturation_preserved_no_redraw',draws=theta,
     component=label,declared_N=N,retained_N=N,discarded_N=0L))
   inverse<-q$B*atanh(x/q$B)
   roundtrip<-max(roundtrip,max(abs(inverse-z)/(1+abs(z))))
   theta[A,at]<-x
  }
 }
 inside<-colSums(!is.finite(theta)|abs(theta)>=q$B)==0L
 valid<-all(inside)&&is.finite(roundtrip)&&roundtrip<=1e-8
 list(valid=valid,reason=if(valid)NULL else 'prior_or_active_inverse_domain_failure_preserved',
  draws=theta,component=label,
  domain_indicator=inside,declared_N=N,retained_N=N,discarded_N=0L,
  domain_outside_N=sum(!inside),component_counts=tabulate(label+1L,nbins=H+1L),
  bounded_inverse_relative_error=roundtrip,variant_id=q$variant_id,
  density_evaluation_scope='D=q/pi0 is evaluated separately; no absolute logq/logprior placeholders',
  full_p_stochastic=TRUE,prior_background_exact_law=TRUE)
}

strict_ratio_export <- function(q) {
 stopifnot(strict_ratio_schema(q))
 list(schema=q$schema,p=q$p,B=q$B,defensive=q$defensive,weights=as.list(q$weights),
  category_weights=as.list(q$category_weights),
  components=lapply(q$components,function(cmp) {
   b<-cmp$base;d<-length(b$active)
   list(active=as.list(as.integer(b$active)),location=as.list(as.numeric(b$location)),
    upper_chol=as.list(as.numeric(b$upper_chol)),dimension=d,df=b$df)
  }))
}
