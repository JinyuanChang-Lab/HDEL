
sm_models <- c('linear','logistic','linearIV','logisticIV')

sm_data <- function(fit,allow_technical=FALSE) {
 stopifnot(is.list(fit),all(c('U','V','y','model')%in%names(fit)),fit$model%in%sm_models)
 banned<-grep('truth|oracle|true_beta|beta_true|^C20$|^geometry$|reference_estimate',names(fit),ignore.case=TRUE,value=TRUE)
 if(length(banned))stop('Forbidden algorithm input: ',paste(banned,collapse=','))
 U<-as.matrix(fit$U);V<-as.matrix(fit$V);y<-as.numeric(fit$y)
 n<-nrow(U);p<-ncol(U);r<-ncol(V);binary<-fit$model%in%c('logistic','logisticIV')
 stopifnot(is.numeric(U),is.numeric(V),n>=2L,p>=1L,nrow(V)==n,r>=1L,length(y)==n,
  all(is.finite(U)),all(is.finite(V)),all(is.finite(y)))
 if(binary)stopifnot(all(y%in%c(0,1)))
 if(fit$model%in%c('linear','logistic'))stopifnot(identical(U,V))
 for(k in c('n','p','r'))if(!is.null(fit[[k]]))stopifnot(fit[[k]]==get(k))
 list(U=U,V=V,y=y,model=fit$model,n=as.integer(n),p=as.integer(p),r=as.integer(r),binary=binary)
}

sm_link <- function(model,eta) {
 stopifnot(model%in%sm_models,is.numeric(eta),all(is.finite(eta)))
 if(model%in%c('logistic','logisticIV')) {
  h<-stats::plogis(eta);list(h=h,hp=h*(1-h))
 } else list(h=eta,hp=rep(1,length(eta)))
}

sm_zero_geometry <- function(dat) {
 w0<-if(dat$binary).25 else 1
 # This is exactly the old U'U / colSums(U^2) when linear.
 list(Gram=w0*crossprod(dat$U),information=w0*colSums(dat$U*dat$U),
  definition='hprime(0)*U^T U; q working geometry only',target_changed=FALSE)
}
