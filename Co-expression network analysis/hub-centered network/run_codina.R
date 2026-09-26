#!/usr/bin/env Rscript
# Run from the standardized package directory; paths are relative to the working directory.
# See README.md for required inputs and the dependency-ordered workflow.
# Analysis parameters, random seeds, plot settings, and output filenames are preserved.

options(stringsAsFactors=FALSE,warn=1)
usage<-function()cat(paste0('Rscript run_codina.R --dir . --out ./new_result_dir\n',
 '--kind both|correlation|pfn --cutoff 0.33 --target PROTEIN\n',
 '--modules members.txt --module M1  optional fixed module restriction\n',
 '--seeds A,B,C --hops 2 --neighbor-cutoff 0.33  optional induced neighborhood\n',
 'Inputs: CI/ and therapy_paired_post/; MEGENA_correlation_results.txt or MEGENA_Network.txt\n'))
args_parse<-function(x){
 a<-list(kind='both',cutoff='0.33',hops='2')
 if(!length(x)||'--help'%in%x){usage();quit(status=0)}
 if(length(x)%%2)stop('Use --option value pairs')
 for(i in seq(1,length(x),2)){
  k<-sub('^--','',x[i]);if(!startsWith(x[i],'--')||!k%in%c('dir','out','kind','cutoff','target','modules','module','seeds','hops','neighbor-cutoff'))stop('Unknown argument: ',x[i])
  a[[k]]<-x[i+1]
 }
 if(is.null(a$dir)||is.null(a$out))stop('Need --dir and --out')
 if(!a$kind%in%c('both','correlation','pfn'))stop('Invalid kind')
 a$cutoff<-as.numeric(a$cutoff)
 if(!is.finite(a$cutoff)||a$cutoff<0||a$cutoff>=1)stop('cutoff must be in [0,1)')
 if(xor(is.null(a$module),is.null(a$modules)))stop('Supply both --modules and --module')
 a$hops<-as.numeric(a$hops)
 if(!is.finite(a$hops)||a$hops<1||a$hops!=floor(a$hops))stop('hops must be a positive integer')
 a[['neighbor-cutoff']]<-if(is.null(a[['neighbor-cutoff']]))a$cutoff else as.numeric(a[['neighbor-cutoff']])
 if(!is.finite(a[['neighbor-cutoff']])||a[['neighbor-cutoff']]<0||a[['neighbor-cutoff']]>=1)stop('neighbor-cutoff must be in [0,1)')
 if(!is.null(a$seeds)){
  a$seeds<-unique(trimws(strsplit(a$seeds,',',fixed=TRUE)[[1]]))
  if(!length(a$seeds)||any(!nzchar(a$seeds)))stop('seeds must contain nonempty comma-separated protein IDs')
 }
 a
}
neighborhood<-function(pre,post,seeds,hops,cutoff,allowed){
 missing<-setdiff(seeds,allowed)
 if(length(missing))stop('Seed proteins not in comparable node universe (or selected module): ',paste(missing,collapse=', '))
 edges<-rbind(pre[abs(pre$value)>cutoff,c('Node.1','Node.2'),drop=FALSE],
              post[abs(post$value)>cutoff,c('Node.1','Node.2'),drop=FALSE])
 edges<-edges[edges$Node.1%in%allowed&edges$Node.2%in%allowed,,drop=FALSE]
 reached<-seeds;distance<-rep(0L,length(seeds));frontier<-seeds
 for(level in seq_len(hops)){
  next_nodes<-unique(c(edges$Node.2[edges$Node.1%in%frontier],edges$Node.1[edges$Node.2%in%frontier]))
  frontier<-setdiff(next_nodes,reached)
  if(!length(frontier))break
  reached<-c(reached,frontier);distance<-c(distance,rep(level,length(frontier)))
 }
 data.frame(id=reached,hop=distance,is_seed=reached%in%seeds)
}
read_edges<-function(path){
 d<-data.table::fread(path,data.table=FALSE,check.names=FALSE)
 w<-intersect(c('rho','weight'),names(d))
 if(!all(c('row','col')%in%names(d))||length(w)!=1)stop('Unexpected input schema: ',path)
 d<-data.frame(Node.1=as.character(d$row),Node.2=as.character(d$col),value=as.numeric(d[[w]]))
 if(anyNA(d)||any(!is.finite(d$value))||any(abs(d$value)>1)||any(!nzchar(d$Node.1))||any(!nzchar(d$Node.2)))stop('Invalid IDs/weights: ',path)
 nself<-sum(d$Node.1==d$Node.2);d<-d[d$Node.1!=d$Node.2,,drop=FALSE]
 p<-pmin(d$Node.1,d$Node.2);q<-pmax(d$Node.1,d$Node.2);d$Node.1<-p;d$Node.2<-q
 exact<-duplicated(d);d<-d[!exact,,drop=FALSE]
 if(anyDuplicated(d[c('Node.1','Node.2')]))stop('Duplicate undirected edge with conflicting weights: ',path)
 cat(path,':',nrow(d),'unique edges; self links removed:',nself,'exact duplicates removed:',sum(exact),'\n')
 d
}
fixed_cutoff<-function(data,cutoff){
 f<-CoDiNA::MakeDiffNet
 e<-new.env(parent=asNamespace('CoDiNA'))
 e$Categorize<-local({requested<-cutoff;original<-get('Categorize',asNamespace('CoDiNA'))
   function(M,cutoff=requested)original(M,cutoff=requested)})
 # Modern data.table rejects upstream by=y$Phi when values look like column names.
 code<-paste(deparse(f,width.cutoff=500L),collapse='\n')
 code<-gsub('by = y$Phi2','by = "Phi2"',code,fixed=TRUE)
 code<-gsub('by = y$Phi','by = "Phi"',code,fixed=TRUE)
 f<-eval(parse(text=code),envir=e)
 f(Data=data,Code=c('Pre','Post'),cutoff=cutoff,stretch=FALSE)
}
write_gz<-function(d,path){con<-gzfile(path,'wt');on.exit(close(con));write.csv(d,con,row.names=FALSE)}
run_kind<-function(a,kind,out,module_ids=NULL){
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 file<-if(kind=='correlation')'MEGENA_correlation_results.txt' else 'MEGENA_Network.txt'
 pre<-read_edges(file.path(a$dir,'CI',file));post<-read_edges(file.path(a$dir,'therapy_paired_post',file))
 node_pre<-unique(c(pre$Node.1,pre$Node.2));node_post<-unique(c(post$Node.1,post$Node.2))
 universe<-union(node_pre,node_post)
 audit<-data.frame(id=universe,in_pre=universe%in%node_pre,in_post=universe%in%node_post)
 audit$in_requested_set<-if(is.null(module_ids))TRUE else universe%in%module_ids
 audit$retained_node_universe<-audit$in_pre&audit$in_post&audit$in_requested_set
 common<-audit$id[audit$retained_node_universe]
 if(!is.null(a$seeds)){
  neighbors<-neighborhood(pre,post,a$seeds,a$hops,a[['neighbor-cutoff']],common)
  write.csv(neighbors,file.path(out,'neighborhood_nodes.csv'),row.names=FALSE)
  common<-neighbors$id
  audit$in_neighborhood<-audit$id%in%common
  audit$retained_node_universe<-audit$retained_node_universe&audit$in_neighborhood
  cat('Union neighborhood:',length(a$seeds),'seeds;',a$hops,'hops;',length(common),'nodes; abs(weight) >',a[['neighbor-cutoff']],'\n')
 }
 write.csv(audit,file.path(out,'node_universe_audit.csv'),row.names=FALSE)
 if(!is.null(module_ids))write.csv(data.frame(id=module_ids,in_pre=module_ids%in%node_pre,in_post=module_ids%in%node_post),file.path(out,'module_member_audit.csv'),row.names=FALSE)
 filter<-function(d)d[d$Node.1%in%common&d$Node.2%in%common,,drop=FALSE]
 pre<-filter(pre);post<-filter(post)
 if(!is.null(a$seeds)){
  write_gz(pre,file.path(out,'neighborhood_pre_edges.csv.gz'))
  write_gz(post,file.path(out,'neighborhood_post_edges.csv.gz'))
 }
 # Prepopulate the union of edges with zero where absent. This retains the intended
 # shared-node universe even when a node is isolated in a filtered input table.
 b1<-data.table::as.data.table(pre);data.table::setnames(b1,'value','raw_pre_weight')
 b2<-data.table::as.data.table(post);data.table::setnames(b2,'value','raw_post_weight')
 raw<-merge(b1,b2,by=c('Node.1','Node.2'),all=TRUE,sort=FALSE)
 if(nrow(raw)==0||length(common)<2)stop('No comparable nodes/edges for ',kind)
 raw$present_pre_input<-!is.na(raw$raw_pre_weight);raw$present_post_input<-!is.na(raw$raw_post_weight)
 prep<-function(col){data.frame(Node.1=raw$Node.1,Node.2=raw$Node.2,value=ifelse(is.na(raw[[col]]),0,raw[[col]]))}
 v1<-prep('raw_pre_weight');v2<-prep('raw_post_weight')
 active<-abs(v1$value)>a$cutoff|abs(v2$value)>a$cutoff
 if(!any(active)){writeLines('No edge exceeds cutoff in either input',file.path(out,'SKIPPED.txt'));return(invisible(NULL))}
 cat('Running',kind,'common nodes:',length(common),'union edges:',nrow(raw),'\n')
 obj<-fixed_cutoff(list(v1,v2),a$cutoff)
 saveRDS(obj,file.path(out,'codina_result.rds'))
 d<-merge(data.table::as.data.table(as.data.frame(obj)),raw,by=c('Node.1','Node.2'),all.x=TRUE,sort=FALSE)
 d$delta_weight_post_minus_pre<-d$raw_post_weight-d$raw_pre_weight
 d$delta_abs_weight<-abs(d$raw_post_weight)-abs(d$raw_pre_weight)
 d$category<-ifelse(d$Phi=='a','shared_same_sign',ifelse(d$Phi=='b','shared_opposite_sign','specific'))
 d$specific_to<-ifelse(d$Phi=='g',ifelse(abs(d$Pre)>a$cutoff,'Pre','Post'),'')
 write_gz(as.data.frame(d),file.path(out,'codina_edges.csv.gz'))
 write_gz(as.data.frame(d[d$Phi=='g']),file.path(out,'specific_edges.csv.gz'))
 write_gz(as.data.frame(d[d$Phi=='b']),file.path(out,'opposite_sign_edges.csv.gz'))
 if(!is.null(a$target))write_gz(as.data.frame(d[d$Node.1==a$target|d$Node.2==a$target]),file.path(out,'target_edges.csv.gz'))
 counts<-as.data.frame(table(d$category));write.csv(counts,file.path(out,'category_counts.csv'),row.names=FALSE)
 # Descriptive degree and absolute-weight strength, not independent hypothesis tests.
 ep<-rbind(data.table::data.table(id=d$Node.1,Pre=d$Pre,Post=d$Post,Phi=d$Phi,specific_to=d$specific_to),
           data.table::data.table(id=d$Node.2,Pre=d$Pre,Post=d$Post,Phi=d$Phi,specific_to=d$specific_to))
 cutoff<-a$cutoff
 stats<-ep[,list(degree_pre=sum(abs(Pre)>cutoff),degree_post=sum(abs(Post)>cutoff),
  strength_pre=sum(abs(Pre)[abs(Pre)>cutoff]),strength_post=sum(abs(Post)[abs(Post)>cutoff]),
  shared_same_sign=sum(Phi=='a'),opposite_sign=sum(Phi=='b'),
  pre_specific=sum(specific_to=='Pre'),post_specific=sum(specific_to=='Post')),by='id']
 stats<-merge(data.table::data.table(id=common),stats,by='id',all.x=TRUE)
 for(k in setdiff(names(stats),'id'))data.table::set(stats,which(is.na(stats[[k]])),k,0)
 stats$delta_degree<-stats$degree_post-stats$degree_pre;stats$delta_strength<-stats$strength_post-stats$strength_pre
 write.csv(as.data.frame(stats),file.path(out,'node_connectivity.csv'),row.names=FALSE)
 # Node labels are CoDiNA score-based classification, distinct from degree changes.
 tryCatch({
  ext<-median(obj$Score_Phi[is.finite(obj$Score_Phi)])
  int<-median(obj$Score_internal[is.finite(obj$Score_internal)])
  if(!is.finite(ext)||!is.finite(int))stop('Non-finite score cutoffs')
  nodes<-CoDiNA::ClusterNodes(obj,cutoff.external=ext,cutoff.internal=int)
  saveRDS(nodes,file.path(out,'codina_node_classes.rds'))
  write.csv(as.data.frame(nodes),file.path(out,'codina_node_classes.csv'),row.names=FALSE)
  write.csv(data.frame(external=ext,internal=int),file.path(out,'node_score_cutoffs.csv'),row.names=FALSE)
 },error=function(e)writeLines(conditionMessage(e),file.path(out,'NODE_CLASSIFICATION_NOTE.txt')))
 summary<-data.frame(kind=kind,shared_nodes=length(common),pre_input_edges=nrow(pre),post_input_edges=nrow(post),
  union_edges=nrow(raw),classified_edges=nrow(d),cutoff=a$cutoff,stretch=FALSE)
 write.csv(summary,file.path(out,'summary.csv'),row.names=FALSE)
 cat(kind,'completed\n');print(counts)
 invisible(summary)
}
main<-function(){
 a<-args_parse(commandArgs(TRUE))
 if(!requireNamespace('CoDiNA',quietly=TRUE)||!requireNamespace('data.table',quietly=TRUE))stop('Install CoDiNA and data.table first')
 if(dir.exists(a$out)&&length(list.files(a$out,all.files=TRUE,no..=TRUE)))stop('Use a new/empty output directory')
 dir.create(a$out,recursive=TRUE,showWarnings=FALSE)
 # Keep user-supplied path to avoid native-encoding normalization of Unicode paths.
 out<-a$out
 log<-file(file.path(out,'run.log'),'wt');sink(log,split=TRUE);on.exit({sink();close(log)},add=TRUE)
 cat('CoDiNA',as.character(packageVersion('CoDiNA')),'start:',format(Sys.time()),'\n')
 cat('Descriptive network classification; not a paired treatment-effect or differential-correlation test.\n')
 cat('stretch=FALSE; absent input edges represented as zero for classification only.\n')
 capture.output(dput(a),file=file.path(out,'arguments.txt'))
 ids<-NULL
 if(!is.null(a$modules)){
  m<-read.delim(a$modules,colClasses='character');if(!all(c('id','module')%in%names(m)))stop('Module file needs id,module')
  ids<-unique(m$id[m$module==a$module]);if(!length(ids))stop('Unknown module: ',a$module)
 }
 kinds<-if(a$kind=='both')c('correlation','pfn')else a$kind
 for(kind in kinds)run_kind(a,kind,file.path(out,kind),ids)
 capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
 cat('Finished:',format(Sys.time()),'\n')
}
tryCatch(main(),error=function(e){message('ERROR: ',conditionMessage(e));quit(status=1L)})
