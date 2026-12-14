csj_schema<-function(q)identical(q$schema,'SOFT_CONTINUOUS_JOINT')

csj_clip<-function(x,B=4)pmax(-.875*B,pmin(.875*B,as.numeric(x)))

csj_sample<-function(q,N,compute_logq=FALSE) {
 stopifnot(csj_schema(q),N>=1L,N==as.integer(N),!compute_logq)
 p<-q$p;N<-as.integer(N);H<-length(q$components);B<-q$B
 label<-sample.int(H+1L,N,replace=TRUE,prob=q$category_weights)-1L
 theta<-q$true_prior$sample(N);maxerror<-0
 for(h in seq_len(H))if(any(label==h)) {
  at<-which(label==h);c<-q$components[[h]];A<-c$active;I<-c$inactive;d<-length(A)
  Z<-matrix(stats::rnorm(d*length(at)),d,length(at));v<-stats::rchisq(length(at),7)
  zz<-sweep(t(c$base$upper_chol)%*%Z,2,sqrt(v/7),'/')
  zz<-sweep(zz,1,c$base$location,'+');xx<-B*tanh(zz/B)
  theta[A,at]<-xx
  if(any(!is.finite(xx))||any(abs(xx)>=B))return(list(valid=FALSE,reason='joint_tanh_saturation_preserved_no_redraw',draws=theta,declared_N=N,retained_N=N,discarded_N=0L))
  maxerror<-max(maxerror,max(abs(B*atanh(xx/B)-zz)/(1+abs(zz))))
  if(length(I)) {
   uu<-matrix(stats::runif(length(I)*length(at)),length(I),length(at))
   flag<-uu<c$coordinate_a[I];ix<-which(flag,arr.ind=TRUE)
   if(nrow(ix)) {
    jj<-I[ix[,1L]];ii<-at[ix[,2L]];z<-stats::rnorm(nrow(ix));w<-stats::rchisq(nrow(ix),7)
    zt<-c$background_location_latent[jj]+c$background_upper[jj]*z/sqrt(w/7)
    xt<-B*tanh(zt/B);cells<-cbind(jj,ii);theta[cells]<-xt
    if(any(!is.finite(xt))||any(abs(xt)>=B))return(list(valid=FALSE,reason='background_tanh_saturation_preserved_no_redraw',draws=theta,declared_N=N,retained_N=N,discarded_N=0L))
    maxerror<-max(maxerror,max(abs(B*atanh(xt/B)-zt)/(1+abs(zt))))
   }
  }
 }
 domain<-colSums(!is.finite(theta)|abs(theta)>=B)==0L;valid<-all(domain)&&is.finite(maxerror)&&maxerror<=1e-8
 list(valid=valid,reason=if(valid)NULL else'joint_continuous_domain_or_inverse_failure_preserved',draws=theta,
  component=label,domain_indicator=domain,domain_outside_N=sum(!domain),
  declared_N=N,retained_N=N,discarded_N=0L,component_counts=tabulate(label+1L,nbins=H+1L),
  bounded_inverse_relative_error=maxerror,full_p_stochastic=TRUE,prior_background_exact_law=TRUE,
  variant_id=q$variant_id,density_evaluation_scope='fixed-design joint Student density and continuous background product')
}

csj_export<-function(q) {
 stopifnot(csj_schema(q))
 list(schema=q$schema,p=q$p,B=q$B,df=q$df,category_weights=as.list(q$category_weights),
  defensive=q$defensive,activity_r=as.list(q$activity_r),components=lapply(q$components,function(c)list(
   role=c$role,center_theta=as.list(c$center_theta),active=as.list(c$active),dimension=length(c$active),
   location=as.list(c$base$location),upper_chol=as.list(as.numeric(c$base$upper_chol)),df=7L,
   joint_s=as.list(c$joint_s),background_location_latent=as.list(c$background_location_latent),
   background_upper=as.list(c$background_upper),coordinate_a=as.list(c$coordinate_a),rescue_used=c$rescue_used)))
}
