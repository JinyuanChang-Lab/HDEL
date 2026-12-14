# Reference-only definitions used by the source regression tests.

jcd_dictionary_q<-function(ctx,cfg,r,stage,last_batch,last_estimate,true_prior,
                           initial_center=numeric(cfg$p)) {
 stopifnot(length(r)==cfg$p,all(is.finite(r)),all(r>=0&r<=1))
 # Use the nine-coordinate anchor from the fixed design geometry.
 anchor<-piv_complete_anchor(ctx,cfg,r,stage,last_batch,last_estimate,initial_center)
 dictionary<-ps_dictionary(anchor,r)
 parts<-lapply(dictionary$parts,function(s)list(
  schema='STRICT_ACTIVE_T_PRIOR_BACKGROUND_COMPONENT_V1',active=s$active,
  base=list(active=s$active,location=s$location,upper_chol=s$upper_chol,df=7L,
   scale_matrix=s$scale_matrix,actual_covariance=(7/5)*s$scale_matrix),
  role='Data-fixed subset joint t; all other coordinates retain exact prior'))
 stopifnot(length(parts)==84L,all(dictionary$weights>=.2/84),
  all(vapply(parts,function(s)length(s$base$active)==6L&&
    all(s$base$location==anchor$base$location[match(s$base$active,anchor$active)]),logical(1))))
 list(schema='STRICT_PRIOR_MATCHED_ACTIVE_T_V1',p=cfg$p,B=4,
  components=parts,weights=dictionary$weights,defensive=.05,
  category_weights=c(.05,.95*dictionary$weights),true_prior=true_prior,
  hs_metadata=list(stage=as.integer(stage),coverage_dictionary_only=TRUE,
   dictionary_is_activity_A=FALSE,dictionary_is_Eq9_support=FALSE,
   all_p_stochastic=TRUE,all_r=cfg$r,prior_background_exact_law=TRUE,
   no_pooled_posterior_moment_H=TRUE,source='fixed nine-coordinate geometry and six-coordinate marginals'),
  variant_id='SIX_OF_NINE_RHS_DICTIONARY',
  dictionary=dictionary,source_location9=as.numeric(anchor$base$location),
  data_fixed_geometry=piv_fixed_geometry(ctx,cfg))
}

jcd_make_q<-function(parent,r,mode,ctx,cfg,last_batch,last_estimate,stage,
                     initial_center=numeric(cfg$p)) {
 expected<-if(mode=='soft')'SOFT_CONTINUOUS_JOINT'else'STRICT_PRIOR_MATCHED_ACTIVE_T_V1'
 stopifnot(identical(parent$schema,expected),cfg$prior=='RHS',cfg$B==4)
 alpha<-as.numeric(cfg$joint_coverage_alpha)
 stopifnot(length(alpha)==1L,is.finite(alpha),alpha%in%c(.2,.5))
 dictionary<-jcd_dictionary_q(ctx,cfg,r,stage,last_batch,last_estimate,
                             parent$true_prior,initial_center)
 meta<-parent$hs_metadata
 meta$actual_proposal_family<-'JOINT_COVERAGE_ALPHA_MIX_V1'
 meta$parent_proposal_schema<-parent$schema
 meta$coverage<-list(coverage_alpha=alpha,outer_weights=c(1-alpha,alpha),dictionary_defense=.05,
  nominal_parent_anchor_mass=if(mode=='soft')(1-alpha)*.19 else NA_real_,nominal_dictionary_joint_mass=alpha*.95,
  complete9=dictionary$dictionary$complete9,all84_required=TRUE,
  subset_size=6L,subset_is_activity_A=FALSE,subset_is_Eq9_support=FALSE,
  original_J_H_and_current_r_preserved=TRUE,pooled_moment_H_installed=FALSE,
  outside_selected_subset='original exact bounded RHS prior',
  target_unchanged=TRUE,prior_unchanged=TRUE,nu_unchanged=TRUE)
 list(schema='JOINT_COVERAGE_ALPHA_MIX_V1',p=cfg$p,B=4,mode=mode,
  parent_schema=parent$schema,parent_q=parent,dictionary_q=dictionary,
  coverage_alpha=alpha,outer_weights=c(1-alpha,alpha),activity_r=as.numeric(r),true_prior=parent$true_prior,
  hs_metadata=meta,variant_id=paste0('J_ALPHA',format(alpha,nsmall=1),'_SIX_OF_NINE_RHS_COVERAGE'))
}

