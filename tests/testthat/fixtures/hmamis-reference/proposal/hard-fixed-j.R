
h0_id <- "HARD_FIXED_SIZE_PILOT"

h0_repair_parent <- function(parent,r,ctx,cfg,last_batch,last_estimate,
                             center=numeric(cfg$p)) {
  configured_J <- as.integer(cfg$hs_J)
  p <- as.integer(cfg$p)
  zero <- all(center==0)
  J <- if(zero) configured_J else max(1L,configured_J)
  meta <- parent$hs_metadata
  stopifnot(identical(parent$schema,"STRICT_PRIOR_MATCHED_ACTIVE_T_V1"),
            identical(meta$update_mode,"hard"),meta$stage==0L,isTRUE(meta$pilot),
            meta$J==configured_J,J>=1L,J<=p,parent$p==p,parent$B==4,
            length(center)==p,all(is.finite(center)),all(abs(center)<=3.5),
            length(r)==p,all(r==0),all(ctx$guide==0),all(ctx$work$state$theta_work==0),
            is.null(last_batch),is.null(last_estimate),length(parent$components)==2L,
            is.null(meta$theoretical_active)||length(meta$theoretical_active)==0L,
            all(vapply(parent$components,function(z)length(z$active)==0L,logical(1))),
            length(parent$category_weights)==3L,parent$category_weights[2L]>0)
  # Before learning, rank the pilot block by seed magnitude with deterministic ties.
  A <- if(zero) hs_select(r,"hard",J) else
    sort(utils::head(order(-abs(center),seq_len(p)),J))
  if(zero)stopifnot(identical(A,seq_len(J)))
  geometry <- hs_cov(A,ctx,cfg)
  sigma <- geometry$actual_covariance
  stopifnot(identical(dim(sigma),c(J,J)),!geometry$empirical_used,
            all(is.finite(sigma)),all(diag(chol(sigma))>0))
  # Match the bounded Student transformation used by the learned hard parts.
  jac <- 1-(center[A]/4)^2
  latent <- 4*atanh(center/4)
  base <- student_t_component(A,latent,sigma/outer(jac,jac),p=p,df=7,inactive_scale=.03,
                        covariance_floor=1e-6,covariance_ceiling=4,
                        location_bound=6,inactive_scale_bounds=c(1e-5,2),
                        name="theoretical_activity_main")
  original <- parent$components[[1L]]
  original$active <- A
  original$base <- base
  original$theta_location <- center[A]
  original$theta_covariance <- sigma
  parent$components[[1L]] <- original
  parent$hs_metadata$theoretical_active <- A
  parent$hs_metadata$theoretical_active_dimension <- J
  parent$hs_metadata$main_covariance <- geometry
  parent$hs_metadata$initial_hard_policy <- if(zero) h0_id else "FIXED_J_USER_CENTER"
  parent
}
