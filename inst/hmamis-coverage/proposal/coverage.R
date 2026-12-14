jcd_schema<-function(q)identical(q$schema,'JOINT_COVERAGE_ALPHA_MIX_V1')

jcd_sample<-function(q,N,parent_sample,compute_logq=FALSE) {
 stopifnot(jcd_schema(q),N>=1L,N==as.integer(N),!compute_logq,
  q$coverage_alpha%in%c(.2,.5),identical(q$outer_weights,c(1-q$coverage_alpha,q$coverage_alpha)))
 N<-as.integer(N);label<-sample.int(2L,N,replace=TRUE,prob=q$outer_weights)
 children<-list(q$parent_q,q$dictionary_q)
 theta<-matrix(NA_real_,q$p,N);flat<-integer(N);valid<-TRUE;errors<-numeric()
 for(h in 1:2) {
  at<-which(label==h)
  if(!length(at))next
  b<-parent_sample(children[[h]],length(at),compute_logq=FALSE)
  if(is.matrix(b$draws)&&identical(dim(b$draws),c(as.integer(q$p),as.integer(length(at)))))
   theta[,at]<-b$draws else valid<-FALSE
  if(length(b$component)==length(at))flat[at]<-if(h==1L)b$component else length(q$parent_q$components)+1L+b$component
  valid<-valid&&isTRUE(b$valid)
  if(!is.null(b$bounded_inverse_relative_error))errors<-c(errors,b$bounded_inverse_relative_error)
 }
 domain<-colSums(!is.finite(theta)|abs(theta)>=q$B)==0L
 valid<-valid&&all(domain)&&length(errors)>0L&&all(is.finite(errors))&&max(errors)<=1e-8
 list(valid=valid,reason=if(valid)NULL else'coverage_child_or_domain_failure_preserved_no_redraw',
  draws=theta,component=flat,outer_component=label,
  outer_component_counts=tabulate(label,2L),
  component_counts=tabulate(flat+1L,length(q$parent_q$components)+86L),
  domain_indicator=domain,domain_outside_N=sum(!domain),declared_N=N,retained_N=N,discarded_N=0L,
  bounded_inverse_relative_error=if(length(errors))max(errors)else Inf,
  full_p_stochastic=TRUE,prior_background_exact_law=TRUE,
  dictionary_is_activity_A=FALSE,dictionary_is_Eq9_support=FALSE,
  variant_id=q$variant_id,
  density_evaluation_scope='Complete outer mixture and complete84 dictionary; never birth-selected term alone')
}

jcd_export<-function(q,parent_export) {
 stopifnot(jcd_schema(q));d<-q$dictionary_q$dictionary
 list(schema=q$schema,p=q$p,B=q$B,mode=q$mode,parent_schema=q$parent_schema,
  parent_proposal=parent_export(q$parent_q),dictionary_proposal=parent_export(q$dictionary_q),
  coverage_alpha=q$coverage_alpha,outer_weights=as.list(q$outer_weights),activity_r=as.list(q$activity_r),
  dictionary_metadata=list(schema=d$schema,complete9=as.list(d$complete9),
   frozen_r=as.list(d$frozen_r),bernoulli_p=as.list(d$bernoulli_p),raw_v=as.list(d$raw_v),
   weights=as.list(d$weights),source_U9=as.list(as.numeric(d$source_U9)),
   source_C9=as.list(as.numeric(d$source_C9)),
   source_location9=as.list(q$dictionary_q$source_location9),
   all_84_terms_required=TRUE,subset_is_activity_A=FALSE,subset_is_Eq9_support=FALSE,
   outside_subset_exact_prior=TRUE,pooled_H_installed=FALSE,
   construction='actual stored U6=chol((U9^T U9)[S,S]); legal df7 six-dimensional Student'))
}
