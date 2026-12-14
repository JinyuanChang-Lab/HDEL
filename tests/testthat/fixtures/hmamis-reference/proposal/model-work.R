
sm_work_context <- function(dat) {
 work<-mex_make_work_context(dat$U,dat$V,dat$y)
 work$model<-dat$model;work$binary<-dat$binary
 work$U<-dat$U;work$V<-dat$V;work$y<-dat$y
 if(dat$binary) {
  D0<-crossprod(dat$V,dat$U*.25)/dat$n
  work$A<-D0;work$b<-drop(crossprod(dat$V,dat$y-.5))/dat$n
  work$H<-crossprod(D0);work$H<-(work$H+t(work$H))/2;work$diag_H<-diag(work$H)
  work$definition<-'Q(theta)=||Vt(y-expit(U theta))/n||^2; Jacobian recomputed at own work anchor'
 }
 work
}

sm_work_values <- function(work,theta,derivatives=TRUE) {
 z<-sm_link(work$model,drop(work$U%*%theta));residual<-work$y-z$h
 g<-drop(crossprod(work$V,residual))/work$n
 if(!derivatives)return(list(Q=sum(g^2),g=g))
 D<-crossprod(work$V,work$U*z$hp)/work$n
 list(Q=sum(g^2),g=g,D=D,H=crossprod(D),half_negative_gradient=drop(crossprod(D,g)))
}

sm_work_update <- function(ctx,cfg,batch,preliminary,score,center,active,stage) {
 work<-ctx$work
 if(!isTRUE(work$binary))return(mex_update(ctx,cfg,batch,preliminary,score,center,active,stage))
 p<-work$p;before<-as.numeric(work$state$theta_work);r<-as.numeric(score)
 stopifnot(isTRUE(preliminary$valid),length(before)==p,all(is.finite(before)),
  all(abs(before)<=3.5),length(r)==p,all(is.finite(r)),all(r>=0&r<=1),stage>work$state$last_stage)
 held<-mexs_top(abs(before),which(abs(before)>1e-8),12L)
 posterior<-mexs_top(r,which(r>.5),12L);anchor<-numeric(p);anchor[held]<-before[held]
 za<-sm_work_values(work,anchor);half_gradient<-za$half_negative_gradient
 diagH<-diag(za$H);score_epsilon<-max(1e-12,.Machine$double.eps*max(1,max(diagH)))
 work_score<-abs(half_gradient)/sqrt(pmax(0,diagH)+score_epsilon)
 retained<-union(held,posterior);gradient<-mexs_top(work_score,setdiff(seq_len(p),retained),12L)
 before_rotation<-union(retained,gradient);rotation_start<-as.integer(((as.double(stage)-1)*4)%%p)+1L
 canonical_cycle<-as.integer(((rotation_start-1L+seq.int(0L,p-1L))%%p)+1L)
 rotation<-utils::head(canonical_cycle[!canonical_cycle%in%before_rotation],min(4L,p-length(before_rotation)))
 block<-as.integer(sort(unique(c(before_rotation,rotation))));stopifnot(length(block)<=40L)
 Hblock<-za$H[block,block,drop=FALSE];ridge_base<-if(length(block))mean(diag(Hblock))else 0
 eta<-max(1e-12,1e-6*max(0,ridge_base));regularized<-Hblock+diag(eta,length(block));rhs<-half_gradient[block]
 solution<-tryCatch({C<-chol(regularized);as.numeric(backsolve(C,forwardsolve(t(C),rhs)))},error=function(e)e)
 solve_ok<-is.numeric(solution)&&length(solution)==length(block)&&all(is.finite(solution))
 alphas<-c(0,.25,.5,1);candidate_Q<-candidate_penalty<-candidate_objective<-rep(Inf,4L)
 candidates<-matrix(NA_real_,p,4L)
 if(solve_ok) {
  for(k in seq_along(alphas)) {
   theta<-anchor;theta[block]<-theta[block]+alphas[k]*solution;theta<-mexs_clip_center(theta)
   candidates[,k]<-theta;candidate_Q[k]<-sm_work_values(work,theta,FALSE)$Q
   candidate_penalty[k]<-eta*sum((theta-anchor)^2);candidate_objective[k]<-candidate_Q[k]+candidate_penalty[k]
  }
  selected_index<-which.min(candidate_objective);theta_work<-candidates[,selected_index]
 } else {theta_work<-before}
 next_center<-mexs_clip_center(.75*theta_work+.25*preliminary$ordinarymean)
 if(solve_ok)stopifnot(sm_work_values(work,theta_work,FALSE)$Q<=za$Q+1e-10*(1+abs(za$Q)))
 work$state$theta_work<-as.numeric(theta_work);work$state$last_stage<-as.integer(stage)
 work$state$updates<-as.integer(work$state$updates+1L)
 list(score=r,center=next_center,active=block)
}
