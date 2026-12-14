
reference_hard_option <- function(cfg,name,default) {
 value<-cfg[[name,exact=TRUE]];if(is.null(value))default else value
}

reference_hard_clip_location <- function(x,bound=3.5) pmax(-bound,pmin(bound,as.numeric(x)))

reference_hard_work_anchor <- function(ctx,cfg) {
 stopifnot(is.list(ctx$work),is.environment(ctx$work$state))
 x<-as.numeric(ctx$work$state$theta_work)
 stopifnot(length(x)==cfg$p,all(is.finite(x)))
 reference_hard_clip_location(x,reference_hard_option(cfg,'hs_location_bound',3.5))
}

reference_hard_geometry <- function(ctx,cfg,anchor) {
 # W is a positive definite q working precision, not a target Hessian.
 work<-ctx$work;U<-as.matrix(work$U);V<-as.matrix(work$V);y<-as.numeric(work$y)
 p<-as.integer(cfg$p);n<-as.integer(cfg$n);r<-as.integer(cfg$r)
 stopifnot(length(anchor)==p,all(is.finite(anchor)),nrow(U)==n,ncol(U)==p,
  nrow(V)==n,ncol(V)==r,length(y)==n,is.finite(cfg$nu),cfg$nu>0)
 old<-work$state$reference_hard_geometry_cache
 if(is.list(old)&&identical(old$anchor,as.numeric(anchor))&&identical(old$nu,as.numeric(cfg$nu))&&
  identical(old$model,cfg$model)&&old$n==n&&old$p==p&&old$r==r)return(old)
 eta<-drop(U%*%anchor);binary<-cfg$model%in%c('logistic','logisticIV')
 h<-if(binary)stats::plogis(eta)else eta
 hp<-if(binary)h*(1-h)else rep(1,n)
 G<-crossprod(V,U*hp)/n
 moments<-V*(y-h);centered<-sweep(moments,2,colMeans(moments),'-')
 D<-cfg$nu^2+colMeans(centered*centered)/n
 P<-crossprod(sweep(G,1,sqrt(D),'/'));P<-(P+t(P))/2
 information_raw<-colSums(U*U*hp)
 # Enforce the proposal tail-scale upper bound.
 min_information<-(7-2)/(7*(2/4)^2)
 information<-pmax(information_raw,min_information)
 W<-P;diag(W)<-diag(W)+information
 W<-(W+t(W))/2;ridge<-max(1e-12,1e-7*mean(diag(W)))
 stopifnot(all(is.finite(P)),all(is.finite(D)),all(D>0),all(is.finite(W)),
  all(is.finite(information)),all(information>0),is.finite(ridge),ridge>0)
 out<-list(schema='SD7_RELINEARIZED_WORK_GEOMETRY_V1',anchor=as.numeric(anchor),
  model=cfg$model,n=n,p=p,r=r,nu=as.numeric(cfg$nu),G=G,D=D,P=P,W=W,ridge=ridge,
  information_raw=information_raw,information=information,
  information_floor=min_information,information_floor_used=information_raw<min_information,
  hprime=hp,working_only=TRUE,target_changed=FALSE,
  definition='G=Vt[U*hprime(Uanchor)]/n; D=nu^2+populationVar(V*(y-h(Uanchor)))/n; W=Gt diag(1/D)G+diag(sum_i hp_i Uij^2)',
  prior_role='No target prior change; W and hp are proposal geometry only',
  target_calls=0L,RNG_used=FALSE)
 work$state$reference_hard_geometry_cache<-out
 out
}

reference_hard_covariance <- function(active,geometry,cfg,last_batch=NULL,last_estimate=NULL) {
 active<-as.integer(active);d<-length(active)
 stopifnot(!anyDuplicated(active),all(active%in%seq_len(cfg$p)))
 floor<-reference_hard_option(cfg,'hs_covariance_floor',1e-6)
 ceiling<-reference_hard_option(cfg,'hs_covariance_ceiling',.25)
 ew<-reference_hard_option(cfg,'hs_empirical_weight',.3)
 stopifnot(is.finite(ew),ew>=0,ew<=1,is.finite(floor),floor>0,is.finite(ceiling),ceiling>=floor)
 if(!d)return(list(value=matrix(numeric(),0L,0L),active=active,empirical_used=FALSE))
 Q<-geometry$W[active,active,drop=FALSE]+diag(geometry$ridge,d)
 working<-chol2inv(chol(Q));working<-(working+t(working))/2
 empirical_used<-!is.null(last_batch)&&!is.null(last_estimate)
 empirical<-NULL
 if(empirical_used) {
  stopifnot(isTRUE(last_estimate$valid),is.matrix(last_batch$draws),nrow(last_batch$draws)==cfg$p,
   length(last_estimate$weights)==ncol(last_batch$draws))
  w<-as.numeric(last_estimate$weights)
  stopifnot(all(is.finite(w)),all(w>=0),abs(sum(w)-1)<1e-8)
  x<-last_batch$draws[active,,drop=FALSE];mu<-drop(x%*%w);Z<-sweep(x,1,mu,'-')
  empirical<-tcrossprod(sweep(Z,2,sqrt(w),'*'))
  requested<-(1-ew)*working+ew*empirical
 } else requested<-working
 projection<-student_t_project_covariance(requested,d,floor,ceiling)
 list(value=projection$value,active=active,working=working,empirical=empirical,
  empirical_used=empirical_used,empirical_weight=if(empirical_used)ew else 0,
  projection=projection,meaning='Actual covariance; existing t7 component converts to scale5/7 exactly once')
}

reference_hard_gap_reference <- function(work_anchor,information,work_active,p) {
 eligible<-work_active[abs(work_anchor[work_active])>1e-8]
 z<-abs(work_anchor[eligible])*sqrt(information[eligible])
 ord<-order(-z,eligible);indices<-eligible[ord];values<-z[ord]
 cap<-min(12L,length(indices));large<-sqrt(2*log(max(2L,p)))
 boundary<-integer();ratios<-numeric();selected<-NA_integer_
 if(length(indices)>=2L&&cap>=2L) {
  boundary<-seq_len(min(cap-1L,length(indices)-1L))
  ratios<-values[boundary]/pmax(values[boundary+1L],1e-12)
  eligible_gap<-which(values[boundary]>=large & ratios>=1.5)
  if(length(eligible_gap))selected<-eligible_gap[which.max(ratios[eligible_gap])]
 }
 strong<-length(selected)==1L&&!is.na(selected)
 k<-if(strong)boundary[selected]else cap
 near_k<-if(strong)min(cap,k+as.integer(ceiling(sqrt(k))))else cap
 core<-sort(utils::head(indices,k));nearby<-sort(utils::head(indices,near_k))
 list(core=as.integer(core),nearby=as.integer(nearby),strong_gap=strong,
  selected_rank=if(strong)as.integer(k)else NA_integer_,
  selected_ratio=if(strong)ratios[selected]else NA_real_,large_cutoff=large,
  rank_indices=indices,rank_values=values,checked_boundaries=boundary,checked_ratios=ratios,
  cap=12L,ratio_threshold=1.5,
  rule='Largest adjacent standardized-work ratio>=1.5 with upper score>=sqrt(2logp), within ranks1..11; no qualifying gap=>top12. Nearby core=min(12,k+ceil(sqrt(k))).')
}

reference_hard_component_specification <- function(score,mode,center,work_active,ctx,cfg,
 last_batch=NULL,last_estimate=NULL,stage=0L) {
 mode<-match.arg(mode,c('hard','soft'));p<-as.integer(cfg$p)
 score<-as.numeric(score);work_active<-sort(as.integer(work_active))
 stopifnot(length(score)==p,all(is.finite(score)),all(score>=0&score<=1),
  !anyDuplicated(work_active),all(work_active%in%seq_len(p)),length(work_active)<=40L,
  length(center)==p,all(is.finite(center)),stage>=0L,stage==as.integer(stage))
 J<-as.integer(reference_hard_option(cfg,'hs_J',round(.05*p)))
 A<-if(stage==0L)integer()else hs_select(score,mode,J)
 work_anchor<-reference_hard_work_anchor(ctx,cfg);geometry<-reference_hard_geometry(ctx,cfg,work_anchor)
 posterior_center<-if(!is.null(last_estimate)&&isTRUE(last_estimate$valid))as.numeric(last_estimate$ordinarymean)else as.numeric(center)
 stopifnot(length(posterior_center)==p,all(is.finite(posterior_center)))
 gap<-reference_hard_gap_reference(work_anchor,geometry$information,work_active,p)
 shell<-sort(setdiff(gap$nearby,gap$core))
 # Cap the shell at four; use the full solve outside it.
 if(length(shell)>4L) {
  rank<-abs(work_anchor[shell])*sqrt(geometry$information[shell])
  shell<-sort(utils::head(shell[order(-rank,shell)],4L))
 }
 s<-length(shell);masks<-seq.int(0L,as.integer(2^s)-1L)
 subsets<-lapply(masks,function(mask)if(s)shell[as.logical(as.integer(intToBits(mask))[seq_len(s)])]else integer())
 shell_blocks<-lapply(subsets,function(T)as.integer(sort(union(gap$core,T))))
 locations<-list(reference_hard_clip_location(posterior_center),work_anchor)
 blocks<-list(A,work_active);names(blocks)<-names(locations)<-c('posterior_adaptive','full_internal_work_rescue')
 labels<-list(list(kind='posterior_adaptive',weight=.2,active=A),
  list(kind='full_internal_work_rescue',weight=.2,active=work_active))
 for(k in seq_along(subsets))for(amplitude in c(.75,1,1.25)) {
  name<-paste0('shell_mask',masks[k],'_amp',format(amplitude,nsmall=1))
  blocks[[name]]<-shell_blocks[[k]];locations[[name]]<-reference_hard_clip_location(amplitude*work_anchor)
  labels[[length(labels)+1L]]<-list(kind='uniform_shell_reference',mask=masks[k],
   subset=as.integer(subsets[[k]]),active=shell_blocks[[k]],amplitude=amplitude,
   weight=.6/(3*length(subsets)))
 }
 covariances<-lapply(blocks,reference_hard_covariance,geometry=geometry,cfg=cfg,
  last_batch=last_batch,last_estimate=last_estimate)
 weights<-c(.2,.2,rep(.6/(3*length(subsets)),3*length(subsets)))
 stopifnot(length(weights)==length(blocks),abs(sum(weights)-1)<1e-12,length(subsets)==2^s)
 list(A=A,J=J,work_active=work_active,compact=gap$core,nearby=gap$nearby,gap_selection=gap,
  shell=as.integer(shell),shell_subsets=subsets,shell_component_labels=labels,
  blocks=blocks,locations=locations,covariances=covariances,geometry=geometry,weights=weights,
  mode=mode,score=score,pilot=stage==0L,stage=as.integer(stage),
  center_rule='Posterior main0.2/full Q-work rescue0.2/uniform all-shell-subsets amplitude0.75/1/1.25 family0.6; normalized zero-centered backgrounds outside each actual block.',
  compact_rule=gap$rule)
}

reference_hard_metadata <- function(spec,cfg,variant,background) {
 list(schema='SD7_PROPOSAL_METADATA_V1',variant=variant,stage=spec$stage,prior=cfg$prior,
  update_mode=spec$mode,pilot=spec$pilot,J=spec$J,theoretical_active=spec$A,
  theoretical_active_dimension=length(spec$A),work_active=spec$work_active,
  work_active_dimension=length(spec$work_active),compact_reference_active=spec$compact,
  compact_reference_dimension=length(spec$compact),nearby_reference_active=spec$nearby,
  nearby_reference_dimension=length(spec$nearby),gap_selection=spec$gap_selection,
  shell_coordinates=spec$shell,shell_dimension=length(spec$shell),shell_subsets=spec$shell_subsets,
  shell_component_labels=spec$shell_component_labels,
  shell_family_components=3L*length(spec$shell_subsets),
  sampling_labels='IID known mixture labels; unhit labels are not redrawn or treated as posterior zero',activity=spec$score,
  component_weights=spec$weights,defensive=.05,center_rule=spec$center_rule,
  compact_rule=spec$compact_rule,geometry_anchor=spec$geometry$anchor,
  geometry_definition=spec$geometry$definition,geometry_working_only=TRUE,
  background_family=background,posterior_dimension=cfg$p,all_p_stochastic=TRUE,
  target_unchanged=TRUE,prior_unchanged=TRUE,nu_unchanged=TRUE,annealing=FALSE,
  target_calls=0L,RNG_used=FALSE,
  theory_scope='Predictable normalized proposal mixture within basic MAMIS importance framework; asymptotic sufficient bounds not certified by a finite pilot')
}

reference_hard_make_q <- function(score,mode,center,work_active,ctx,cfg,
 last_batch=NULL,last_estimate=NULL,stage=0L) {
 spec<-reference_hard_component_specification(score,mode,center,work_active,ctx,cfg,last_batch,last_estimate,stage)
 family<-if(cfg$prior=='RHS')'rhs'else'laplace'
 stopifnot(cfg$prior%in%c('RHS','Laplace'),cfg$s0>=1L,cfg$s0<cfg$p,cfg$slab>0,cfg$rate==10,
  abs(cfg$tau-cfg$s0/((cfg$p-cfg$s0)*sqrt(cfg$n)))<1e-14,
  is.function(ctx$prior$sample),is.function(ctx$prior$log_univariate_density))
 params<-list(B=cfg$B,tau=cfg$tau,slab=cfg$slab,rate=cfg$rate)
 components<-lapply(seq_along(spec$blocks),function(k)spike_student_t_component(
  active=spec$blocks[[k]],location=spec$locations[[k]],covariance=spec$covariances[[k]]$value,
  p=cfg$p,df=7,information=spec$geometry$information,family=family,params=params,
  activity_score=spec$score,mode=spec$mode,spike_weight=.98,grid_size=48L,
  covariance_floor=reference_hard_option(cfg,'hs_covariance_floor',1e-6),
  covariance_ceiling=reference_hard_option(cfg,'hs_covariance_ceiling',.25),location_bound=3.5,
  inactive_scale_bounds=c(1e-5,2),name=names(spec$blocks)[k]))
 q<-spike_student_t_proposal(components,spec$weights,ctx$prior,.05,cfg$B)
 q$hs_metadata<-reference_hard_metadata(spec,cfg,'HARD_UNIFORM_SHELLS',
  'Existing normalized independent prior-work spike98/t7tail02, hp information at own current work anchor')
 q$reference_hard_geometry<-spec$geometry;q$reference_hard_covariances<-spec$covariances
 q$reference_hard_locations<-spec$locations
 q
}

reference_hard_work_values <- function(work,cfg,theta,derivatives=TRUE) {
 eta<-drop(work$U%*%theta);binary<-cfg$model%in%c('logistic','logisticIV')
 h<-if(binary)stats::plogis(eta)else eta
 g<-drop(crossprod(work$V,work$y-h))/cfg$n
 excess<-sign(g)*pmax(abs(g)-cfg$nu,0)
 out<-list(g=g,excess=excess,hinge=sum(excess^2),max_moment=max(abs(g)),
  inside=all(abs(g)<=cfg$nu))
 if(derivatives) {
  hp<-if(binary)h*(1-h)else rep(1,cfg$n)
  D<-crossprod(work$V,work$U*hp)/cfg$n
  violated<-which(abs(g)>cfg$nu)
  out$D<-D;out$violated<-violated
  out$half_gradient<-drop(crossprod(D,excess))
  out$H<-if(length(violated))crossprod(D[violated,,drop=FALSE])else matrix(0,cfg$p,cfg$p)
 }
 out
}

reference_hard_rank_nested_base_specification <- reference_hard_component_specification

reference_hard_rank_nested_base_metadata <- reference_hard_metadata

reference_hard_component_specification <- function(score,mode,center,work_active,ctx,cfg,
 last_batch=NULL,last_estimate=NULL,stage=0L) {
 family<-as.character(reference_hard_option(cfg,'hs_reference_family','BASE'))
 stopifnot(length(family)==1L,!is.na(family),family%in%c('BASE','RANK_NESTED_MINHALF_V1'))
 if(family=='BASE')return(reference_hard_rank_nested_base_specification(score,mode,center,work_active,
  ctx,cfg,last_batch,last_estimate,stage))
 mode<-match.arg(mode,c('hard','soft'));p<-as.integer(cfg$p)
 score<-as.numeric(score);work_active<-sort(as.integer(work_active))
 stopifnot(length(score)==p,all(is.finite(score)),all(score>=0&score<=1),
  !anyDuplicated(work_active),all(work_active%in%seq_len(p)),length(work_active)<=40L,
  length(center)==p,all(is.finite(center)),stage>=0L,stage==as.integer(stage),
  length(cfg$s0)==1L,is.finite(cfg$s0),cfg$s0>=1L,cfg$s0==as.integer(cfg$s0))
 J<-as.integer(reference_hard_option(cfg,'hs_J',round(.05*p)))
 A<-if(stage==0L)integer()else hs_select(score,mode,J)
 work_anchor<-reference_hard_work_anchor(ctx,cfg);geometry<-reference_hard_geometry(ctx,cfg,work_anchor)
 posterior_center<-if(!is.null(last_estimate)&&isTRUE(last_estimate$valid))as.numeric(last_estimate$ordinarymean)else as.numeric(center)
 stopifnot(length(posterior_center)==p,all(is.finite(posterior_center)))
 eligible<-work_active[abs(work_anchor[work_active])>1e-8]
 rank_score<-abs(work_anchor[eligible])*sqrt(geometry$information[eligible])
 ord<-order(-rank_score,eligible);rank_indices<-eligible[ord];rank_values<-rank_score[ord]
 ref_s0<-as.integer(reference_hard_option(cfg,'hs_reference_s0',12L));stopifnot(length(ref_s0)==1L,!is.na(ref_s0),ref_s0==12L)
 requested_sizes<-as.integer(c(ceiling(ref_s0/2),ceiling(3*ref_s0/4),ref_s0))
 sizes<-as.integer(unique(pmin(requested_sizes,length(rank_indices))))
 nested_blocks<-lapply(sizes,function(k)as.integer(sort(utils::head(rank_indices,k))))
 amplitudes<-c(.5,1,2)
 locations<-list(reference_hard_clip_location(posterior_center),work_anchor)
 blocks<-list(A,work_active);names(blocks)<-names(locations)<-c('posterior_adaptive','full_internal_work_rescue')
 labels<-list(list(kind='posterior_adaptive',weight=.2,active=A),
  list(kind='full_internal_work_rescue',weight=.2,active=work_active))
 reference_weight<-.6/(length(nested_blocks)*length(amplitudes))
 for(k in seq_along(nested_blocks))for(amplitude in amplitudes) {
  name<-paste0('rank_nested_size',sizes[k],'_amp',format(amplitude,nsmall=1))
  blocks[[name]]<-nested_blocks[[k]];locations[[name]]<-reference_hard_clip_location(amplitude*work_anchor)
  labels[[length(labels)+1L]]<-list(kind='rank_nested_reference',nested_size=sizes[k],
   active=nested_blocks[[k]],amplitude=amplitude,weight=reference_weight)
 }
 covariances<-lapply(blocks,reference_hard_covariance,geometry=geometry,cfg=cfg,
  last_batch=last_batch,last_estimate=last_estimate)
 weights<-c(.2,.2,rep(reference_weight,length(nested_blocks)*length(amplitudes)))
 stopifnot(length(weights)==length(blocks),abs(sum(weights)-1)<1e-12,length(sizes)>=1L,
  !anyDuplicated(sizes),all(sizes>=0L),all(sizes<=length(rank_indices)))
 rule<-'Own work nonzero coordinates ranked by abs(theta_work)*sqrt(information), canonical index ties; nested fixed-reference ceil(reference_s0/2),ceil(3*reference_s0/4),reference_s0=12 clipped to available rank count and deduplicated; fixed multiplicative amplitudes0.5/1/2, uniform reference weights total0.6.'
 list(A=A,J=J,work_active=work_active,compact=nested_blocks[[1L]],nearby=nested_blocks[[length(nested_blocks)]],
  gap_selection=NULL,shell=integer(),shell_subsets=list(),shell_component_labels=labels,
  blocks=blocks,locations=locations,covariances=covariances,geometry=geometry,weights=weights,
  mode=mode,score=score,pilot=stage==0L,stage=as.integer(stage),
  center_rule='Posterior main0.2/full Q-work rescue0.2/nested data-ranked work references with amplitudes0.5/1/2 total0.6; normalized zero-centered backgrounds outside each actual block.',
  compact_rule=rule,reference_family='RANK_NESTED_MINHALF_V1',nested_requested_sizes=requested_sizes,
  nested_sizes=sizes,nested_blocks=nested_blocks,rank_indices=as.integer(rank_indices),rank_values=rank_values,
  reference_amplitudes=amplitudes,reference_component_count=length(nested_blocks)*length(amplitudes))
}

reference_hard_metadata <- function(spec,cfg,variant,background) {
 out<-reference_hard_rank_nested_base_metadata(spec,cfg,variant,background)
 if(!identical(spec$reference_family,'RANK_NESTED_MINHALF_V1'))return(out)
 out$variant<-'HARD_RANKED_NESTED_BLOCKS'
 out$reference_family<-'RANK_NESTED_MINHALF_V1'
 out$reference_component_labels<-spec$shell_component_labels
 out$reference_family_components<-as.integer(spec$reference_component_count)
 out$reference_amplitudes<-spec$reference_amplitudes
 out$nested_requested_sizes<-spec$nested_requested_sizes
 out$nested_reference_sizes<-spec$nested_sizes
 out$nested_reference_blocks<-spec$nested_blocks
 out$work_rank_indices<-spec$rank_indices;out$work_rank_values<-spec$rank_values
 out$shell_component_labels<-NULL
 out$shell_family_components<-0L
 out$gap_selection<-NULL
 out$global_gradient_rescue_used<-FALSE
 out$reference_selection_truth_used<-FALSE
 out$reference_selection_target_calls<-0L
 out
}

reference_hard_unmodified_work_anchor <- reference_hard_work_anchor

reference_hard_pre_radial_specification <- reference_hard_component_specification

reference_hard_pre_radial_metadata <- reference_hard_metadata

reference_hard_work_anchor <- function(ctx,cfg) {
 rule<-as.character(reference_hard_option(cfg,'hs_reference_center_rule','RAW'))
 stopifnot(length(rule)==1L,!is.na(rule),rule%in%c('RAW','RADIAL_NU'))
 if(rule=='RAW')return(reference_hard_unmodified_work_anchor(ctx,cfg))
 raw<-reference_hard_unmodified_work_anchor(ctx,cfg)
 factor<-as.numeric(reference_hard_option(cfg,'hs_reference_nu_factor',1))
 stopifnot(length(factor)==1L,is.finite(factor),factor%in%c(.75,1),
  length(cfg$nu)==1L,is.finite(cfg$nu),cfg$nu>0,
  is.list(ctx$work),is.environment(ctx$work$state))
 U<-as.matrix(ctx$work$U);V<-as.matrix(ctx$work$V);y<-as.numeric(ctx$work$y)
 stopifnot(nrow(U)==cfg$n,ncol(U)==cfg$p,nrow(V)==cfg$n,ncol(V)==cfg$r,
  length(y)==cfg$n,length(raw)==cfg$p,all(is.finite(raw)))
 binary<-cfg$model%in%c('logistic','logisticIV')
 stopifnot(cfg$model%in%c('linear','linearIV','logistic','logisticIV'))
 eta<-drop(U%*%raw);alphas<-seq(0,1,by=1/8);working_nu<-factor*cfg$nu
 moments<-lapply(alphas,function(alpha) {
  h<-if(binary)stats::plogis(alpha*eta)else alpha*eta
  g<-drop(crossprod(V,y-h))/cfg$n
  stopifnot(length(g)==cfg$r,all(is.finite(g)))
  excess<-pmax(abs(g)-working_nu,0)
  list(gbar=g,supnorm=max(abs(g)),hinge=sum(excess^2))
 })
 supnorm<-vapply(moments,function(z)z$supnorm,numeric(1))
 hinge<-vapply(moments,function(z)z$hinge,numeric(1))
 feasible<-supnorm<=working_nu
 selected<-if(any(feasible))which(feasible)[1L]else which.min(hinge)
 alpha<-alphas[selected];reference<-as.numeric(alpha*raw)
 stopifnot(length(selected)==1L,is.finite(alpha),alpha>=0,alpha<=1,
  all(is.finite(reference)),all(abs(reference)<=3.5))
 meta<-list(schema='HARD_WORK_RADIAL_GUIDE_V1',rule='RADIAL_NU',model=cfg$model,
  n=cfg$n,p=cfg$p,r=cfg$r,actual_target_nu=as.numeric(cfg$nu),
  reference_working_nu=as.numeric(working_nu),reference_nu_factor=factor,
  raw_reference_anchor=raw,reference_anchor=reference,selected_alpha=alpha,
  grid_alpha=alphas,grid_moment_supnorm=supnorm,grid_hinge=hinge,
  grid_feasible=feasible,any_feasible=any(feasible),
  raw_moment_supnorm=supnorm[length(alphas)],reference_moment_supnorm=supnorm[selected],
  raw_working_gap=supnorm[length(alphas)]-working_nu,
  reference_working_gap=supnorm[selected]-working_nu,
  raw_actual_target_gap=supnorm[length(alphas)]-cfg$nu,
  reference_actual_target_gap=supnorm[selected]-cfg$nu,
  reference_feasible_at_working_nu=feasible[selected],
  reference_feasible_at_actual_target_nu=supnorm[selected]<=cfg$nu,
  raw_gbar=moments[[length(alphas)]]$gbar,reference_gbar=moments[[selected]]$gbar,
  selection_rule='Smallest grid alpha with full-r supnorm<=factor*actual_nu; if none, minimum full-r squared positive excess and smallest-alpha tie.',
  selection_status=if(any(feasible))'first_feasible_grid_alpha'else'minimum_hinge_grid_fallback',
  monotonicity_assumed=FALSE,bisection_used=FALSE,
  raw_anchor_is_clipped_original_work_anchor=TRUE,real_work_state_changed=FALSE,
  posterior_center_changed=FALSE,actual_target_nu_changed=FALSE,
  target_changed=FALSE,prior_changed=FALSE,target_calls=0L,RNG_used=FALSE)
 ctx$work$state$reference_hard_radial_metadata<-meta
 reference
}

reference_hard_component_specification <- function(score,mode,center,work_active,ctx,cfg,
 last_batch=NULL,last_estimate=NULL,stage=0L) {
 rule<-as.character(reference_hard_option(cfg,'hs_reference_center_rule','RAW'))
 stopifnot(length(rule)==1L,!is.na(rule),rule%in%c('RAW','RADIAL_NU'))
 if(rule=='RAW')return(reference_hard_pre_radial_specification(score,mode,center,work_active,
  ctx,cfg,last_batch,last_estimate,stage))
 before<-list(theta_work=ctx$work$state$theta_work,last_stage=ctx$work$state$last_stage,
  updates=ctx$work$state$updates)
 spec<-reference_hard_pre_radial_specification(score,mode,center,work_active,
  ctx,cfg,last_batch,last_estimate,stage)
 after<-list(theta_work=ctx$work$state$theta_work,last_stage=ctx$work$state$last_stage,
  updates=ctx$work$state$updates)
 stopifnot(identical(before,after),
  is.list(ctx$work$state$reference_hard_radial_metadata),
  identical(ctx$work$state$reference_hard_radial_metadata$rule,'RADIAL_NU'),
  identical(as.numeric(spec$geometry$anchor),as.numeric(ctx$work$state$reference_hard_radial_metadata$reference_anchor)))
 spec$reference_center_rule<-'RADIAL_NU'
 spec$reference_radial<-ctx$work$state$reference_hard_radial_metadata
 stopifnot('full_internal_work_rescue'%in%names(spec$locations))
 spec$locations[['full_internal_work_rescue']]<-spec$reference_radial$raw_reference_anchor
 spec$raw_full_work_rescue_center_preserved<-TRUE
 spec$center_rule<-paste0(spec$center_rule,
  ' Shell/nested reference locations, ranking and geometry use the radial reference anchor. Full internal-work rescue location retains the original raw anchor with covariance/information from radial geometry. Posterior mean center and real work state remain unchanged.')
 spec
}

reference_hard_metadata <- function(spec,cfg,variant,background) {
 out<-reference_hard_pre_radial_metadata(spec,cfg,variant,background)
 if(!identical(spec$reference_center_rule,'RADIAL_NU'))return(out)
 out$reference_center_rule<-'RADIAL_NU'
 out$reference_family<-as.character(reference_hard_option(cfg,'hs_reference_family','BASE'))
 out$reference_radial<-spec$reference_radial
 out$reference_radial_real_work_state_unchanged<-TRUE
 out$reference_radial_posterior_center_unchanged<-TRUE
 out$reference_radial_actual_target_nu_unchanged<-TRUE
 out$raw_full_work_rescue_center_preserved<-TRUE
 out$full_work_rescue_covariance_rule<-'Original raw location; covariance/information computed at radial reference anchor.'
 out$reference_feasibility_scope<-'Full unmasked radial anchor only. Masked shell/nested component centers, raw rescue center and generated samples are not certified feasible by this grid check.'
 out$radial_nu_factor_interpretation<-'Smaller factor is a stricter moment constraint and can require a larger alpha or no feasible grid point; no monotonicity or greater-contraction claim.'
 out$proposal_change_scope<-'Joint radial-reference center/geometry/ranking change, not a pure-center causal contrast.'
 out
}

reference_hard_fusion_parent_metadata <- reference_hard_metadata

reference_hard_fusion_grid_calibrate <- function(ctx,cfg,raw_anchor,block) {
 block<-as.integer(block);p<-as.integer(cfg$p);n<-as.integer(cfg$n);r<-as.integer(cfg$r)
 stopifnot(length(raw_anchor)==p,!anyDuplicated(block),all(block%in%seq_len(p)),
  all(is.finite(raw_anchor)),is.finite(cfg$nu),cfg$nu>0)
 U<-as.matrix(ctx$work$U);V<-as.matrix(ctx$work$V);y<-as.numeric(ctx$work$y)
 stopifnot(nrow(U)==n,ncol(U)==p,nrow(V)==n,ncol(V)==r,length(y)==n)
 binary<-cfg$model%in%c('logistic','logisticIV')
 stopifnot(cfg$model%in%c('linear','linearIV','logistic','logisticIV'))
 masked<-numeric(p);masked[block]<-raw_anchor[block]
 alphas<-c(.5,.75,1,1.25,1.5)
 candidates<-lapply(alphas,function(alpha) {
  location<-reference_hard_clip_location(alpha*masked)
  eta<-if(length(block))drop(U[,block,drop=FALSE]%*%location[block])else numeric(n)
  h<-if(binary)stats::plogis(eta)else eta
  residual<-y-h;moments<-V*residual
  gbar<-colMeans(moments)
  variance<-colMeans(sweep(moments,2,gbar,'-')^2)
  D<-cfg$nu^2+variance/n
  Q<-sum(gbar*gbar/D)
  stopifnot(length(gbar)==r,length(D)==r,all(is.finite(D)),all(D>0),
   is.finite(Q),Q>=0,all(location[-block]==0)||length(block)==0L)
  list(alpha=alpha,Q=Q,max_moment=max(abs(gbar)),D_min=min(D),D_max=max(D),
   location=location,all_r_moments=r)
 })
 scores<-vapply(candidates,`[[`,numeric(1),'Q')
 # Exact ordering, no posterior/target evaluation or assumed monotonicity.
 selected<-order(scores,abs(alphas-1),alphas)[1L]
 center<-candidates[[selected]]$location
 list(block=block,requested_alpha=alphas,grid_Q=scores,
  grid_max_moment=vapply(candidates,`[[`,numeric(1),'max_moment'),
  grid_D_min=vapply(candidates,`[[`,numeric(1),'D_min'),
  grid_D_max=vapply(candidates,`[[`,numeric(1),'D_max'),
  selected_index=as.integer(selected),selected_alpha=alphas[selected],selected_Q=scores[selected],
  masked_raw_center=masked,selected_center=center,actual_target_nu=as.numeric(cfg$nu),
  Q_rule='sum(full_r_gbar^2/(actual_nu^2+population_variance(full_r_moments)/n))',
  ordering_rule='minimum exact Q; then smallest abs(alpha-1); then smallest alpha',
  prior_changed=FALSE,nu_changed=FALSE,real_work_changed=FALSE,RNG_used=FALSE,target_calls=0L)
}

reference_hard_component_specification <- function(score,mode,center,work_active,ctx,cfg,
 last_batch=NULL,last_estimate=NULL,stage=0L) {
 stopifnot(identical(as.character(reference_hard_option(cfg,'hs_reference_center_rule','RAW')),'RAW'))
 before<-list(theta_work=ctx$work$state$theta_work,last_stage=ctx$work$state$last_stage,
  updates=ctx$work$state$updates)
 spec<-reference_hard_rank_nested_base_specification(score,mode,center,work_active,ctx,cfg,
  last_batch,last_estimate,stage)
 raw<-as.numeric(spec$geometry$anchor);p<-as.integer(cfg$p)
 stopifnot(length(raw)==p,identical(raw,reference_hard_unmodified_work_anchor(ctx,cfg)),
  length(spec$blocks)>=3L,abs(sum(spec$weights[3:length(spec$weights)])-.6)<1e-12)
 eligible<-as.integer(work_active[abs(raw[work_active])>1e-8])
 z<-abs(raw[eligible])*sqrt(spec$geometry$information[eligible])
 ord<-order(-z,eligible);rank_indices<-eligible[ord];rank_values<-z[ord]
 ref_s0<-as.integer(reference_hard_option(cfg,'hs_reference_s0',12L));stopifnot(length(ref_s0)==1L,!is.na(ref_s0),ref_s0==12L)
 requested<-as.integer(c(ceiling(ref_s0/2),ceiling(3*ref_s0/4),ref_s0))
 sizes<-as.integer(unique(pmin(requested,length(rank_indices))))
 blocks<-lapply(sizes,function(k)as.integer(sort(utils::head(rank_indices,k))))
 calibration<-lapply(blocks,function(B)reference_hard_fusion_grid_calibrate(ctx,cfg,raw,B))
 relative_amplitudes<-c(.75,1,1.25)
 old_n<-length(spec$weights);old_weights<-spec$weights;old_labels<-spec$shell_component_labels
 spec$weights[3:old_n]<-spec$weights[3:old_n]/2
 for(k in 3:old_n)spec$shell_component_labels[[k]]$weight<-spec$weights[k]
 min_weight<-.3/(length(blocks)*length(relative_amplitudes))
 for(k in seq_along(blocks))for(a in relative_amplitudes) {
  nm<-paste0('fusion_min_size',sizes[k],'_rel',format(a,nsmall=2))
  B<-blocks[[k]];location<-reference_hard_clip_location(a*calibration[[k]]$selected_center)
  spec$blocks[[nm]]<-B;spec$locations[[nm]]<-location
  spec$covariances[[nm]]<-reference_hard_covariance(B,spec$geometry,cfg,last_batch,last_estimate)
  spec$weights<-c(spec$weights,min_weight)
  spec$shell_component_labels[[length(spec$shell_component_labels)+1L]]<-list(
   kind='fusion_mask_then_grid_reference',active=B,nested_size=sizes[k],
   grid_alpha=calibration[[k]]$selected_alpha,relative_amplitude=a,weight=min_weight)
 }
 after<-list(theta_work=ctx$work$state$theta_work,last_stage=ctx$work$state$last_stage,
  updates=ctx$work$state$updates)
 stopifnot(identical(before,after),length(spec$weights)==length(spec$blocks),
  length(spec$locations)==length(spec$blocks),length(spec$covariances)==length(spec$blocks),
  all(spec$weights>0),abs(sum(spec$weights)-1)<1e-12,
  identical(as.numeric(spec$locations[['full_internal_work_rescue']]),raw))
 spec$reference_family<-'FUSION_GRID_V1'
 spec$reference_center_rule<-'MASK_THEN_FULL_R_GRID_Q'
 spec$fusion<-list(schema='HARD_GRID_CENTER_BLOCKS',requested_sizes=requested,
  nested_sizes=sizes,nested_blocks=blocks,work_rank_indices=rank_indices,work_rank_values=rank_values,
  grid_alpha=c(.5,.75,1,1.25,1.5),relative_amplitudes=relative_amplitudes,calibration=calibration,
  original_G_component_count=old_n,original_G_weights=old_weights,
  original_G_labels=old_labels,original_G_family_weight=.3,calibrated_MIN_family_weight=.3,
  posterior_weight=.2,raw_fullwork_weight=.2,raw_fullwork_center_preserved=TRUE,
  raw_geometry_covariance_preserved=TRUE,actual_target_nu=as.numeric(cfg$nu),
  center_rule='Mask raw work to each ranked block, clip each candidate alpha*masked center, evaluate all r moments, select minimum standardized Q; retain .75/1/1.25 around the selected masked center.',
  covariance_rule='All component covariance/information uses the unchanged raw full-work geometry, with original empirical mixing and projection.',
  feasible_claim=FALSE,model_dimension_changed=FALSE,actual_target_changed=FALSE,
  prior_changed=FALSE,real_work_changed=FALSE,truth_used=FALSE,RNG_used=FALSE,target_calls=0L)
 spec$center_rule<-'FUSION: posterior .2/raw full-work .2/original G shells .3/masked-block full-r-grid-Q references .3; original normalized stochastic backgrounds.'
 spec
}

reference_hard_metadata <- function(spec,cfg,variant,background) {
 base_spec<-spec;base_spec$reference_center_rule<-'RAW'
 out<-reference_hard_fusion_parent_metadata(base_spec,cfg,variant,background)
 out$variant<-'FUSION_GRID_V1';out$reference_family<-'FUSION_GRID_V1'
 out$reference_center_rule<-'MASK_THEN_FULL_R_GRID_Q'
 out$fusion<-spec$fusion
 out$component_labels<-spec$shell_component_labels
 out$shell_component_labels<-spec$shell_component_labels[seq_len(spec$fusion$original_G_component_count)]
 out$component_weights<-spec$weights
 out$proposal_component_count<-length(spec$weights)
 out$all_p_stochastic<-TRUE;out$all_r_moments_in_grid<-as.integer(cfg$r)
 out$target_unchanged<-TRUE;out$prior_unchanged<-TRUE;out$nu_unchanged<-TRUE
 out$RNG_used<-FALSE;out$target_calls<-0L
 out
}

reference_hard_blockfit_grid_specification <- reference_hard_component_specification

reference_hard_blockfit_grid_metadata <- reference_hard_metadata

reference_hard_blockfit_calibrate <- function(ctx,cfg,raw_anchor,block) {
 block<-as.integer(block);p<-as.integer(cfg$p);n<-as.integer(cfg$n);r<-as.integer(cfg$r)
 stopifnot(length(raw_anchor)==p,!anyDuplicated(block),all(block%in%seq_len(p)),
  all(is.finite(raw_anchor)),is.finite(cfg$nu),cfg$nu>0,length(block)<=12L)
 U<-as.matrix(ctx$work$U);V<-as.matrix(ctx$work$V);y<-as.numeric(ctx$work$y)
 stopifnot(nrow(U)==n,ncol(U)==p,nrow(V)==n,ncol(V)==r,length(y)==n)
 binary<-cfg$model%in%c('logistic','logisticIV')
 stopifnot(cfg$model%in%c('linear','linearIV','logistic','logisticIV'))
 masked<-numeric(p);masked[block]<-raw_anchor[block]
 X<-U[,block,drop=FALSE];d<-length(block)
 evaluate<-function(beta,D,derivatives=FALSE) {
  stopifnot(length(beta)==d,all(is.finite(beta)),all(abs(beta)<=3.5))
  eta<-if(d)drop(X%*%beta)else numeric(n)
  h<-if(binary)stats::plogis(eta)else eta
  g<-drop(crossprod(V,y-h))/n
  stopifnot(length(g)==r,all(is.finite(g)))
  ans<-list(beta=as.numeric(beta),Q=sum(g*g/D),gbar=g,max_moment=max(abs(g)))
  if(derivatives&&d) {
   hp<-if(binary)h*(1-h)else rep(1,n)
   G<-crossprod(V,X*hp)/n
   H<-crossprod(G,sweep(G,1,D,'/'))
   rhs<-drop(crossprod(G,g/D))
   stopifnot(identical(dim(G),c(r,as.integer(d))),all(is.finite(H)),all(is.finite(rhs)))
   ans$H<-(H+t(H))/2;ans$rhs<-rhs
  }
  stopifnot(is.finite(ans$Q),ans$Q>=0)
  ans
 }
 eta0<-if(d)drop(X%*%masked[block])else numeric(n)
 h0<-if(binary)stats::plogis(eta0)else eta0
 moments<-V*(y-h0);g0<-colMeans(moments)
 D<-cfg$nu^2+colMeans(sweep(moments,2,g0,'-')^2)/n
 stopifnot(length(D)==r,all(is.finite(D)),all(D>0))
 alphas<-c(.5,.75,1,1.25,1.5)
 candidates<-lapply(alphas,function(alpha)evaluate(reference_hard_clip_location(alpha*masked[block]),D))
 grid_Q<-vapply(candidates,`[[`,numeric(1),'Q')
 selected<-order(grid_Q,abs(alphas-1),alphas)[1L]
 current<-candidates[[selected]]
 starting<-current
 max_iterations<-6L;steps<-c(1,.5,.25,.125,.0625)
 trace<-list();termination<-if(d)'max_iterations'else'empty_block'
 if(d)for(iter in seq_len(max_iterations)) {
  state<-evaluate(current$beta,D,TRUE)
  ridge<-1e-6*max(1,mean(diag(state$H)))
  direction<-drop(chol2inv(chol(state$H+diag(ridge,d)))%*%state$rhs)
  stopifnot(length(direction)==d,all(is.finite(direction)),is.finite(ridge),ridge>0)
  line<-lapply(steps,function(step)evaluate(reference_hard_clip_location(current$beta+step*direction),D))
  line_Q<-vapply(line,`[[`,numeric(1),'Q')
  best<-order(line_Q,-steps)[1L]
  tolerance<-1e-10*max(1,current$Q)
  accepted<-line_Q[best]<current$Q-tolerance
  trace[[iter]]<-list(iteration=as.integer(iter),before_Q=current$Q,ridge=ridge,
   direction=direction,step_grid=steps,line_Q=line_Q,selected_step=if(accepted)steps[best]else 0,
   selected_index=as.integer(best),accepted=accepted,
   after_Q=if(accepted)line_Q[best]else current$Q,
   beta_before=current$beta,beta_after=if(accepted)line[[best]]$beta else current$beta,
   strict_improvement_tolerance=tolerance,all_r=r)
  if(!accepted){termination<-'no_predeclared_step_strictly_improves_fixed_Q';break}
  current<-line[[best]]
 }
 final<-numeric(p);final[block]<-current$beta
 stopifnot(all(is.finite(final)),all(abs(final)<=3.5),
  all(final[setdiff(seq_len(p),block)]==0),current$Q<=starting$Q+1e-12)
 list(block=block,requested_alpha=alphas,grid_Q=grid_Q,
  grid_max_moment=vapply(candidates,`[[`,numeric(1),'max_moment'),
  grid_D_min=rep(min(D),length(alphas)),grid_D_max=rep(max(D),length(alphas)),
  selected_index=as.integer(selected),selected_alpha=alphas[selected],selected_Q=current$Q,
  masked_raw_center=masked,selected_center=final,actual_target_nu=as.numeric(cfg$nu),
  calibration_kind='JOINT_BLOCK_GAUSS_NEWTON_FIXED_D',fixed_D=D,D_anchor_center=masked,
  initial_grid_center=as.numeric(replace(numeric(p),block,starting$beta)),
  initial_grid_Q=starting$Q,final_joint_Q=current$Q,
  warm_start_alpha=alphas[selected],warm_start_index=as.integer(selected),
  final_is_not_restricted_to_scalar_ray=TRUE,iterations=length(trace),max_iterations=max_iterations,
  line_search_steps=steps,iteration_trace=trace,termination=termination,
  ridge_rule='1e-6*max(1,mean(diag(G_B^T diag(1/D) G_B)))',
  Q_rule='sum(full_r_gbar(beta_B)^2/D_fixed_at_masked_raw_center)',
  ordering_rule='Warm start minimum fixed-D Q; then closest alpha to1; then smallest alpha. GN line search minimum Q; step ties prefer largest step.',
  prior_changed=FALSE,nu_changed=FALSE,real_work_changed=FALSE,RNG_used=FALSE,target_calls=0L)
}

reference_hard_fusion_grid_calibrate <- reference_hard_blockfit_calibrate

reference_hard_component_specification <- function(score,mode,center,work_active,ctx,cfg,
 last_batch=NULL,last_estimate=NULL,stage=0L) {
 spec<-reference_hard_blockfit_grid_specification(score,mode,center,work_active,ctx,cfg,last_batch,last_estimate,stage)
 stopifnot(identical(spec$reference_family,'FUSION_GRID_V1'))
 spec$reference_family<-'FUSION_BLOCKFIT_V1'
 spec$reference_center_rule<-'MASK_THEN_FIXED_D_FULL_R_JOINT_BLOCK_GN'
 spec$fusion$schema<-'HARD_JOINT_BLOCK_CALIBRATION'
 spec$fusion$calibration_kind<-'JOINT_BLOCK_GAUSS_NEWTON_FIXED_D'
 spec$fusion$grid_alpha_role<-'Warm start only; final center is a joint block vector and need not lie on the original raw ray.'
 spec$fusion$max_joint_iterations<-6L
 spec$fusion$joint_line_search_steps<-c(1,.5,.25,.125,.0625)
 spec$fusion$center_rule<-'Mask raw work to each6/9/12 block, fix full-r D at masked raw, choose fixed-grid warm start, at most6 ridge-GN rounds with predeclared strict-Q-decrease clipped line search, then retain .75/1/1.25 around joint center.'
 ng<-spec$fusion$original_G_component_count
 for(k in seq.int(ng+1L,length(spec$shell_component_labels))) {
  label<-spec$shell_component_labels[[k]]
  label$kind<-'fusion_joint_blockfit_reference'
  label$warm_start_alpha<-label$grid_alpha;label$grid_alpha<-NULL
  spec$shell_component_labels[[k]]<-label
 }
 spec$center_rule<-'Conditional FUSION_BLOCKFIT: posterior.2/raw full-work.2/original G shells.3/joint fixed-D full-r block references.3; unchanged raw geometry, normalized stochastic full-p backgrounds and actual target.'
 spec
}

reference_hard_metadata <- function(spec,cfg,variant,background) {
 out<-reference_hard_blockfit_grid_metadata(spec,cfg,variant,background)
 out$variant<-'FUSION_BLOCKFIT_V1';out$reference_family<-'FUSION_BLOCKFIT_V1'
 out$reference_center_rule<-'MASK_THEN_FIXED_D_FULL_R_JOINT_BLOCK_GN'
 out$fusion<-spec$fusion
 out$component_labels<-spec$shell_component_labels
 out$shell_component_labels<-spec$shell_component_labels[seq_len(spec$fusion$original_G_component_count)]
 out$calibration_scope<-'Conditional new proposal regime; V1 failures remain retained. Actual posterior target/prior/nu and real work state unchanged.'
 out
}
