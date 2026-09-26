#!/usr/bin/env Rscript
# Run from the standardized package directory; paths are relative to the working directory.
# See README.md for required inputs and the dependency-ordered workflow.
# Analysis parameters, random seeds, plot settings, and output filenames are preserved.

expressions<-parse('run_codina.R')
for(i in seq_len(length(expressions)-1L))eval(expressions[[i]])
pre<-data.frame(Node.1=c('A','C','A'),Node.2=c('B','D','C'),value=c(.7,.6,.2))
post<-data.frame(Node.1=c('B','A'),Node.2=c('C','B'),value=c(.8,.5))
n<-neighborhood(pre,post,'A',2,.33,LETTERS[1:4])
stopifnot(identical(n$id,c('A','B','C')),identical(n$hop,c(0L,1L,2L)))
stopifnot(setequal(neighborhood(pre,post,c('A','D'),2,.33,LETTERS[1:4])$id,LETTERS[1:4]))
stopifnot(identical(neighborhood(pre,post,'A',1,.33,LETTERS[1:4])$id,c('A','B')))
stopifnot(identical(neighborhood(pre,post,'A',2,.33,c('A','B'))$id,c('A','B')))
stopifnot(inherits(try(neighborhood(pre,post,'Z',2,.33,LETTERS[1:4]),silent=TRUE),'try-error'))
a<-args_parse(c('--dir','fixture','--out','output','--seeds',' A, D,A '))
stopifnot(identical(a$seeds,c('A','D')),a$hops==2,a[['neighbor-cutoff']]==.33)
fixture<-tempfile('codina_neighborhood_');dir.create(fixture)
dir.create(file.path(fixture,'CI'));dir.create(file.path(fixture,'therapy_paired_post'))
input<-function(d) data.frame(row=d$Node.1,col=d$Node.2,weight=d$value)
# D is an observed endpoint in both networks, but three hops from A.
post<-rbind(post,data.frame(Node.1='C',Node.2='D',value=.6))
write.table(input(pre),file.path(fixture,'CI','MEGENA_Network.txt'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(input(post),file.path(fixture,'therapy_paired_post','MEGENA_Network.txt'),sep='\t',row.names=FALSE,quote=FALSE)
a<-args_parse(c('--dir',fixture,'--out',file.path(fixture,'result'),'--seeds','A','--kind','pfn'))
run_kind(a,'pfn',a$out)
n<-read.csv(file.path(a$out,'neighborhood_nodes.csv'))
p<-read.csv(gzfile(file.path(a$out,'neighborhood_pre_edges.csv.gz')))
d<-read.csv(gzfile(file.path(a$out,'codina_edges.csv.gz')))
stopifnot(setequal(n$id,c('A','B','C')),nrow(p)==2L,any(p$value==.2))
stopifnot(nrow(d)==2L,!any(d$Node.1=='D'|d$Node.2=='D'))
stopifnot(any(d$category=='shared_same_sign'),any(d$category=='specific'))
cat('NEIGHBORHOOD_TEST_OK; temporary fixture:',fixture,'\n')
