
hs_option <- function(cfg,name,default) {
 value<-cfg[[name,exact=TRUE]]
 if(is.null(value))default else value
}

hs_select <- function(score,mode,J) {
 mode<-match.arg(mode,c('hard','soft'));score<-as.numeric(score);p<-length(score)
 stopifnot(p>=1L,all(is.finite(score)),all(score>=0&score<=1),
  length(J)==1L,is.finite(J),J==as.integer(J),J>=0L,J<=p)
 if(mode=='hard')as.integer(sort(utils::head(order(-score,seq_len(p)),as.integer(J))))
 else as.integer(which(score>.5))
}

hs_fixed_geometry <- function(ctx,cfg) {
 # A fixed working covariance template at theta=0, not a posterior curvature.
 # The state environment avoids repeated p x p products during q construction.
 work<-ctx$work;stopifnot(is.list(work),is.environment(work$state),
  work$p==cfg$p,work$n==cfg$n,length(cfg$nu)==1L,is.finite(cfg$nu),cfg$nu>0)
 key<-paste(cfg$model,cfg$n,cfg$p,cfg$r,format(cfg$nu,digits=17),sep=':')
 cached<-work$state$hs_fixed_geometry
 if(is.list(cached)&&identical(cached$key,key))return(cached)
 U<-as.matrix(work$U);V<-as.matrix(work$V);y<-as.numeric(work$y)
 stopifnot(nrow(U)==cfg$n,ncol(U)==cfg$p,nrow(V)==cfg$n,ncol(V)==cfg$r,
  length(y)==cfg$n,all(is.finite(U)),all(is.finite(V)),all(is.finite(y)))
 binary<-cfg$model%in%c('logistic','logisticIV')
 h0<-if(binary).5 else 0;hp0<-if(binary).25 else 1
 G<-crossprod(V,U*hp0)/cfg$n
 moments<-V*(y-h0)
 centered<-sweep(moments,2,colMeans(moments),'-')
 D<-cfg$nu^2+colMeans(centered*centered)/cfg$n
 P<-crossprod(sweep(G,1,sqrt(D),'/'));P<-(P+t(P))/2
 ridge<-1e-7*mean(diag(P))
 stopifnot(all(is.finite(P)),all(diag(P)>0),all(is.finite(D)),all(D>0),
  is.finite(ridge),ridge>0)
 out<-list(key=key,P=P,D=D,G=G,ridge=ridge,
  definition='G=Vt(U*hprime(0))/n; D=nu^2+population_var(V*(y-h(0)))/n; P=Gt diag(1/D) G',
  anchor=rep(0,cfg$p),fixed_at='initial zero working point',
  use='Proposal covariance template only; no target Hessian/concentration claim')
 work$state$hs_fixed_geometry<-out
 out
}

hs_cov <- function(active,ctx,cfg,last_batch=NULL,last_estimate=NULL) {
 active<-as.integer(active);p<-cfg$p;d<-length(active)
 stopifnot(!anyDuplicated(active),all(active%in%seq_len(p)))
 floor<-hs_option(cfg,'hs_covariance_floor',1e-6)
 ceiling<-hs_option(cfg,'hs_covariance_ceiling',.25)
 ew<-hs_option(cfg,'hs_empirical_weight',.3)
 stopifnot(length(ew)==1L,is.finite(ew),ew>=0,ew<=1,
  length(floor)==1L,is.finite(floor),floor>0,
  length(ceiling)==1L,is.finite(ceiling),ceiling>=floor)
 if(!d)return(list(actual_covariance=matrix(numeric(),0L,0L),
  requested_covariance=matrix(numeric(),0L,0L),active=active,
  empirical_used=FALSE,empirical_weight=0,floor=floor,ceiling=ceiling))
 geometry<-hs_fixed_geometry(ctx,cfg)
 precision<-geometry$P[active,active,drop=FALSE]+diag(geometry$ridge,d)
 working<-chol2inv(chol(precision));working<-(working+t(working))/2
 empirical_used<-!is.null(last_batch)&&!is.null(last_estimate)
 empirical<-NULL
 if(empirical_used) {
  stopifnot(isTRUE(last_estimate$valid),is.matrix(last_batch$draws),
   nrow(last_batch$draws)==p,length(last_estimate$weights)==ncol(last_batch$draws))
  w<-as.numeric(last_estimate$weights)
  stopifnot(all(is.finite(w)),all(w>=0),abs(sum(w)-1)<1e-8)
  x<-last_batch$draws[active,,drop=FALSE];mu<-drop(x%*%w)
  Z<-sweep(x,1,mu,'-')
  empirical<-tcrossprod(sweep(Z,2,sqrt(w),'*'))
  requested<-(1-ew)*working+ew*empirical
 } else requested<-working
 projected<-student_t_project_covariance(requested,d,floor,ceiling)
 list(actual_covariance=projected$value,requested_covariance=requested,
  active=active,working_covariance=working,empirical_covariance=empirical,
  empirical_used=empirical_used,empirical_weight=if(empirical_used)ew else 0,
  working_geometry=geometry$definition,geometry_anchor=geometry$fixed_at,
  working_ridge=geometry$ridge,projection=projected,floor=floor,ceiling=ceiling,
  meaning='Actual covariance; Student-t scale conversion occurs once in existing student_t_component')
}

hs_make_q <- function(score,mode,center,work_active,ctx,cfg,
 last_batch=NULL,last_estimate=NULL,stage=0L) {
 mode<-match.arg(mode,c('hard','soft'));p<-as.integer(cfg$p)
 score<-as.numeric(score);center<-as.numeric(center);work_active<-as.integer(work_active)
 J<-as.integer(hs_option(cfg,'hs_J',round(.05*p)))
 stopifnot(length(score)==p,all(is.finite(score)),all(score>=0&score<=1),
  length(center)==p,all(is.finite(center)),!anyDuplicated(work_active),
  all(work_active%in%seq_len(p)),length(work_active)<=40L,
  length(stage)==1L,stage==as.integer(stage),stage>=0L,
  cfg$prior%in%c('RHS','Laplace'),length(ctx$information)==p,
  is.function(ctx$prior$sample),is.function(ctx$prior$log_univariate_density))
 pilot<-stage==0L
 A<-if(pilot)integer()else hs_select(score,mode,J)
 work_active<-sort(work_active)
 main_cov<-hs_cov(A,ctx,cfg,last_batch,last_estimate)
 work_cov<-hs_cov(work_active,ctx,cfg,last_batch,last_estimate)
 params<-list(B=cfg$B,tau=cfg$tau,slab=cfg$slab,rate=cfg$rate)
 family<-if(cfg$prior=='RHS')'rhs'else'laplace'
 spike_weight<-hs_option(cfg,'hs_spike_weight',.98)
 weights<-hs_option(cfg,'hs_component_weights',c(.75,.25))
 defensive<-hs_option(cfg,'hs_defensive',.05)
 floor<-hs_option(cfg,'hs_covariance_floor',1e-6)
 ceiling<-hs_option(cfg,'hs_covariance_ceiling',.25)
 location_bound<-hs_option(cfg,'hs_location_bound',3.5)
 stopifnot(length(weights)==2L,all(is.finite(weights)),all(weights>0),
  abs(sum(weights)-1)<1e-12)
 make_component<-function(active,covariance,name) spike_student_t_component(
  active=active,location=center,covariance=covariance,p=p,df=7,
  information=ctx$information,family=family,params=params,
  activity_score=score,mode=mode,spike_weight=spike_weight,grid_size=48L,
  covariance_floor=floor,covariance_ceiling=ceiling,location_bound=location_bound,
  inactive_scale_bounds=c(1e-5,2),name=name)
 main<-make_component(A,main_cov$actual_covariance,'theoretical_activity_main')
 exploration<-make_component(work_active,work_cov$actual_covariance,'independent_moment_work_exploration')
 q<-spike_student_t_proposal(list(main,exploration),weights,ctx$prior,defensive,cfg$B)
 q$hs_metadata<-list(schema='HS_FOURWAY_PROPOSAL_V1',stage=as.integer(stage),
  prior=cfg$prior,update_mode=mode,pilot=pilot,J=J,theoretical_active=A,
  theoretical_active_dimension=length(A),work_active=work_active,
  work_active_dimension=length(work_active),activity=score,
  activity_rule=if(mode=='hard')'fixed-J largest raw posterior activity, deterministic canonical ties'else
   'r=sum raw normalized current-batch importance weight*a(theta); A={r>.5}; no dimension cap',
  main_covariance=main_cov,work_covariance=work_cov,
  main_weight=weights[1L],exploration_weight=weights[2L],defensive=defensive,
  center_role='Root driver supplies common zero or 0.75 moment work+0.25 posterior mean center; not a pure Algorithm2 sample mean',
  background_family='Same B-type normalized prior-work spike plus untruncated t7 in all four cases',
  background_mode=mode,background_continuous_soft_scale='sqrt((df-2)/(df*information_j))*(1+3*r_j)',
  background_hard_scale='sqrt((df-2)/(df*information_j)); activity not used as a background scale',
  background_spike_weight=spike_weight,
  background_location='zero in B-type background, no C conditional background',
  no_HL_gate=TRUE,no_fixed40_override_of_theoretical_A=TRUE,
  moment_work_block_does_not_replace_A=TRUE,posterior_dimension=p,
  all_p_stochastic=TRUE,raw_score_unclipped_except_roundoff_0_1=TRUE,
  target_unchanged=TRUE,prior_unchanged=TRUE,annealing=FALSE,
  target_calls=0L,RNG_used=FALSE,
  exact_q='Original normalized spike_student_t_proposal plus original spike_student_t_sample/spike_student_t_logq, including full actual mixture',
  domain='q defined on R^p; target extended by zero outside original box; retain every generated point and its count',
  theory_scope='Reference hard and soft activity maps; the finite test does not certify asymptotic conditions.')
 q
}
