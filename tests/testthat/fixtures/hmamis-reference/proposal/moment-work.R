
mexs_clip_center <- function(x) pmax(-3.5, pmin(3.5, as.numeric(x)))

mexs_top <- function(value, allowed, size=12L) {
 allowed <- as.integer(allowed)
 if(!length(allowed)||size<=0L)return(integer())
 allowed[utils::head(order(-value[allowed],allowed),min(as.integer(size),length(allowed)))]
}

mex_make_work_context <- function(U,V,y) {
 U<-as.matrix(U);V<-as.matrix(V);y<-as.numeric(y)
 stopifnot(is.numeric(U),is.numeric(V),nrow(U)>0L,ncol(U)>0L,
  nrow(V)==nrow(U),ncol(V)>0L,length(y)==nrow(U),
  all(is.finite(U)),all(is.finite(V)),all(is.finite(y)))
 n<-nrow(U);p<-ncol(U);r<-ncol(V)
 A<-crossprod(V,U)/n;b<-drop(crossprod(V,y))/n
 H<-crossprod(A);H<-(H+t(H))/2
 stopifnot(identical(dim(A),c(as.integer(r),as.integer(p))),
  all(is.finite(A)),all(is.finite(b)),all(is.finite(H)))
 state<-new.env(parent=emptyenv())
 state$theta_work<-numeric(p);state$last_stage<-0L;state$updates<-0L
 list(A=A,b=b,H=H,diag_H=diag(H),n=as.integer(n),p=as.integer(p),r=as.integer(r),
  state=state,definition='A=VtU/n,b=Vty/n; Q(theta)=||b-A theta||^2',
  all_original_moments=TRUE,target_changed=FALSE,new_target_calls=0L,
  initial_state='zero; no old guide, estimator, or evaluation fields')
}

mex_update <- function(ctx,cfg,batch,preliminary,score,center,active,stage) {
 work<-ctx$work;p<-work$p
 stopifnot(is.list(work),is.environment(work$state),isTRUE(preliminary$valid),
  length(preliminary$ordinarymean)==p,all(is.finite(preliminary$ordinarymean)),
  is.numeric(score),length(score)==p,all(is.finite(score)),all(score>=0&score<=1),
  length(center)==p,all(is.finite(center)),
  length(stage)==1L,is.finite(stage),stage>=1L,stage==as.integer(stage),
  stage>work$state$last_stage)
 r<-as.numeric(score);mu<-as.numeric(preliminary$ordinarymean)
 before<-as.numeric(work$state$theta_work)
 stopifnot(length(before)==p,all(is.finite(before)),all(abs(before)<=3.5))
 all_coordinates<-seq_len(p)

 # No arbitrary index retention when the stored working vector is zero.
 held<-mexs_top(abs(before),which(abs(before)>1e-8),12L)
 posterior<-mexs_top(r,which(r>.5),12L)
 anchor<-numeric(p);anchor[held]<-before[held]
 residual_anchor<-work$b-drop(work$A%*%anchor)
 half_gradient<-drop(crossprod(work$A,residual_anchor))
 score_epsilon<-max(1e-12,.Machine$double.eps*max(1,max(work$diag_H)))
 work_score<-abs(half_gradient)/sqrt(pmax(0,work$diag_H)+score_epsilon)
 stopifnot(all(is.finite(work_score)))
 retained<-union(held,posterior)
 gradient<-mexs_top(work_score,setdiff(all_coordinates,retained),12L)
 before_rotation<-union(retained,gradient)
 rotation_start<-as.integer(((as.double(stage)-1)*4)%%p)+1L
 canonical_cycle<-as.integer(((rotation_start-1L+seq.int(0L,p-1L))%%p)+1L)
 rotation<-utils::head(canonical_cycle[!canonical_cycle%in%before_rotation],
  min(4L,p-length(before_rotation)))
 block<-as.integer(sort(unique(c(before_rotation,rotation))))
 stopifnot(length(block)<=40L,!anyDuplicated(block),all(block>=1L&block<=p))

 Q<-function(theta)sum((work$b-drop(work$A%*%theta))^2)
 Q_anchor<-sum(residual_anchor^2)
 Hblock<-work$H[block,block,drop=FALSE]
 ridge_base<-if(length(block))mean(diag(Hblock))else 0
 eta<-max(1e-12,1e-6*max(0,ridge_base))
 regularized<-Hblock+diag(eta,length(block))
 rhs<-half_gradient[block]
 solution<-tryCatch({
  if(!length(block))numeric()else {
   C<-chol(regularized)
   as.numeric(backsolve(C,forwardsolve(t(C),rhs)))
  }
 },error=function(e)e)
 solve_ok<-is.numeric(solution)&&length(solution)==length(block)&&all(is.finite(solution))
 alphas<-c(0,.25,.5,1)
 candidate_Q<-candidate_penalty<-candidate_objective<-rep(Inf,length(alphas))
 candidates<-matrix(NA_real_,p,length(alphas))
 if(solve_ok) {
  for(k in seq_along(alphas)) {
   theta<-anchor;theta[block]<-theta[block]+alphas[k]*solution
   theta<-mexs_clip_center(theta)
   candidates[,k]<-theta
   candidate_Q[k]<-Q(theta)
   candidate_penalty[k]<-eta*sum((theta-anchor)^2)
   candidate_objective[k]<-candidate_Q[k]+candidate_penalty[k]
  }
  stopifnot(is.finite(candidate_objective[1L]))
  selected_index<-which.min(candidate_objective)
  theta_work<-candidates[,selected_index]
 } else {
  # A cheap work solve failure is not a zero/unknown true target evaluation.
  theta_work<-before
 }
 next_center<-mexs_clip_center(.75*theta_work+.25*mu)
 if(solve_ok)stopifnot(Q(theta_work)<=Q_anchor+1e-10*(1+abs(Q_anchor)))
 work$state$theta_work<-as.numeric(theta_work)
 work$state$last_stage<-as.integer(stage)
 work$state$updates<-as.integer(work$state$updates+1L)

 list(score=r,center=next_center,active=block)
}
