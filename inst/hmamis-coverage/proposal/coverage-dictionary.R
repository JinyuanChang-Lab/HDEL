
ps_dictionary<-function(component,r) {
 C<-component$active;stopifnot(length(C)==9L)
 sets<-utils::combn(C,6L,simplify=FALSE);p<- .25+.5*r[C]
 v<-vapply(sets,function(S)prod(p[C%in%S])*prod((1-p)[!C%in%S]),numeric(1))
 weights<-.2/84+.8*v/sum(v);U9<-component$base$upper_chol;C9<-crossprod(U9)
 parts<-lapply(sets,function(S) {
  pos<-match(S,C);cov<-C9[pos,pos,drop=FALSE];U6<-chol(cov)
  stopifnot(all(is.finite(U6)),all(diag(U6)>=1e-5),all(abs(U6)<=6),all(U6[lower.tri(U6)]==0),
   max(abs(crossprod(U6)-cov))<=1e-10*max(1,max(abs(cov))))
  list(active=as.integer(S),position=as.integer(pos),prior_complement=as.integer(setdiff(C,S)),
   location=as.numeric(component$base$location[pos]),upper_chol=U6,df=7L,
   scale_matrix=crossprod(U6),construction='numerically constructed chol of principal block of actual U9^T U9; sampled/evaluated as stored legal t6-dim df7')
 })
 stopifnot(length(parts)==84L,all(weights>=.2/84),abs(sum(weights)-1)<1e-12)
 list(schema='FIXED_COMPLETE9_CHOOSE6_84_CONTINUOUS_WEIGHTS_V1',complete9=as.integer(C),parts=parts,
  frozen_r=as.numeric(r[C]),bernoulli_p=as.numeric(p),raw_v=v,weights=weights,
  component_count=84L,subset_size=6L,df=7L,weight_floor=.2/84,defensive_dictionary_share=.2,
  source_U9=U9,source_C9=C9,truth_used=FALSE,posterior_support_used=FALSE,new_K=0L)
}
