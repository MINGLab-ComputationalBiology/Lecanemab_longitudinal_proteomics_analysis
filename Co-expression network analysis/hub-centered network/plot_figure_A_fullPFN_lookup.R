#!/usr/bin/env Rscript
# Run from the standardized package directory; paths are relative to the working directory.
# See README.md for required inputs and the dependency-ordered workflow.
# Analysis parameters, random seeds, plot settings, and output filenames are preserved.

# Contract: fixed union of Figure B nodes; induced edges queried in COMPLETE PFNs.
# R-only quantitative panel, 120 x 100 mm. Descriptive, no expression-P filtering.
if(.Platform$OS.type=='windows') invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
suppressPackageStartupMessages(library(ggplot2))
base <- '.'
out <- file.path(base,'Figure_A_fullPFN_lookup');dir.create(out,recursive=TRUE,showWarnings=FALSE)
n <- read.csv(file.path(base,'Figure_B_twohop_enrichment/native_twohop_nodes.csv'))
old <- read.csv(file.path(base,'Figure_B_twohop_enrichment/native_twohop_edges.csv'))
key <- function(a,b)paste(pmin(a,b),pmax(a,b),sep='::')
old$key <- key(old$Node.1,old$Node.2)
paths <- file.path(base,c('CI','therapy_paired_post'),'MEGENA_Network.txt')
pf <- lapply(paths,function(f){d<-read.delim(f);d<-d[abs(d$weight)>.33,];d$key<-key(d$row,d$col);stopifnot(!anyDuplicated(d$key));d})
mods <- c('M124','M93','M90');cls<-c('Shared','CI+ only','Post only')
tabs<-edges<-audit<-list()
for(m in mods){
  nodes<-unique(n$protein[n$module==m])
  sel<-lapply(pf,function(d)d[d$row %in% nodes & d$col %in% nodes,])
  keys<-union(sel[[1]]$key,sel[[2]]$key)
  i<-match(keys,sel[[1]]$key);j<-match(keys,sel[[2]]$key)
  a<-!is.na(i);b<-!is.na(j)
  cl<-ifelse(a & b,'Shared',ifelse(a,'CI+ only','Post only'))
  endpoints<-do.call(rbind,strsplit(keys,'::',fixed=TRUE))
  ed<-data.frame(module=m,Node.1=endpoints[,1],Node.2=endpoints[,2],edge_key=keys,
    in_CI_fullPFN=a,in_Post_fullPFN=b,weight_CI=sel[[1]]$weight[i],weight_Post=sel[[2]]$weight[j],class=cl,
    in_CI_native=keys %in% old$key[old$module==m & old$condition=='CI'],
    in_Post_native=keys %in% old$key[old$module==m & old$condition=='Post'])
  stopifnot(all(!ed$in_CI_native | a),all(!ed$in_Post_native | b))
  ed$rescued_shared <- cl=='Shared' & xor(ed$in_CI_native,ed$in_Post_native)
  counts<-as.integer(table(factor(cl,levels=cls)))
  tabs[[m]]<-data.frame(module=m,class=cls,count=counts,union_edges=length(keys),percent=counts/length(keys)*100)
  audit[[m]]<-data.frame(module=m,fixed_nodes=length(nodes),CI_edges=sum(a),Post_edges=sum(b),shared=sum(a&b),union_edges=length(keys),rescued_shared=sum(ed$rescued_shared),extra_edges_neither_native=sum(!ed$in_CI_native & !ed$in_Post_native))
  edges[[m]]<-ed
}
d<-do.call(rbind,tabs);au<-do.call(rbind,audit);all_edges<-do.call(rbind,edges)
write.csv(d,file.path(out,'Figure_A_source_data.csv'),row.names=FALSE)
write.csv(au,file.path(out,'fullPFN_lookup_audit.csv'),row.names=FALSE)
write.csv(all_edges,file.path(out,'edges_for_A_and_network.csv'),row.names=FALSE)
write.csv(all_edges[all_edges$rescued_shared,],file.path(out,'rescued_shared_edges.csv'),row.names=FALSE)
d$module<-factor(d$module,levels=mods);d$class<-factor(d$class,levels=cls)
d$label<-sprintf('%d\n%.1f%%',d$count,d$percent)
d$label[d$count==0]<-''
top<-data.frame(module=factor(mods,levels=mods),N=au$union_edges)
p<-ggplot(d,aes(module,percent,fill=class))+
 geom_col(width=.65,color='white',linewidth=.35,position=position_stack(reverse=TRUE))+
 geom_text(aes(label=label),position=position_stack(vjust=.5,reverse=TRUE),size=2.8,family='Arial')+
 geom_text(data=top,aes(module,104,label=paste0('N = ',N)),inherit.aes=FALSE,size=2.6,family='Arial')+
 scale_fill_manual(values=c('Shared'='#8DC5BA','CI+ only'='#E0B07A','Post only'='#91AED1'))+
 scale_y_continuous(limits=c(0,109),breaks=seq(0,100,25),expand=expansion(mult=c(0,0)))+
 scale_x_discrete(labels=c(M124='M124\nTREM2',M93='M93\nCD163 / CSF1R',M90='M90\nSix hubs'))+
 labs(title='PFN edge overlap on fixed protein sets',subtitle='Union of Figure B nodes; edges queried in full PFNs',x=NULL,y='Percentage of union edges',fill=NULL,
 caption='Both endpoints must belong to the fixed protein set.\nPFN |r| > 0.33; no group-specific hop restriction on edges.')+
 theme_classic(base_size=8,base_family='Arial')+
 theme(plot.title=element_text(size=9,face='bold'),plot.subtitle=element_text(size=7),axis.text=element_text(size=7,color='black'),legend.position='bottom',legend.text=element_text(size=7),legend.key.size=grid::unit(3,'mm'),plot.caption=element_text(size=6.5,hjust=0),plot.margin=margin(8,8,8,8))
pre<-file.path(out,'Figure_A_fullPFN_lookup')
grDevices::cairo_pdf(paste0(pre,'.pdf'),width=120/25.4,height=100/25.4,family='Arial');print(p);dev.off()
svglite::svglite(paste0(pre,'.svg'),width=120/25.4,height=100/25.4);print(p);dev.off()
ggsave(paste0(pre,'.png'),p,width=120,height=100,units='mm',dpi=300,device=ragg::agg_png,bg='white')
ggsave(paste0(pre,'.tiff'),p,width=120,height=100,units='mm',dpi=600,device=ragg::agg_tiff,compression='lzw',bg='white')
ft<-pdftools::pdf_data(paste0(pre,'.pdf'),font_info=TRUE)[[1]];stopifnot(min(ft$font_size)>=5)
write.csv(ft,file.path(out,'PDF_text_audit.csv'),row.names=FALSE)
writeLines(c('Fixed node set = union of independently defined Figure B two-hop neighborhoods, including hubs.',
 'Look up every edge between these fixed nodes in BOTH full MEGENA PFNs after abs(weight)>0.33. No per-condition distance-to-hub restriction during edge lookup.',
 'Shared = same unordered endpoint pair in both thresholded full PFNs. CI+/Post only = present only in that thresholded PFN. Not raw correlation or a differential-correlation test.',
 'Include qualifying edges between fixed nodes even if absent from both native extracted subgraphs. Do not extend to external endpoints.',
 'Denominator = unique edge union on fixed nodes. Node treatment P values do not enter the analysis. Figure B enrichment is unchanged.',
 'edges_for_A_and_network.csv is the single source for subsequent matching network plots. Previous two-lobe native-neighborhood network is not updated by this script.',
 'Descriptive overlap only; not a treatment causal effect or a statistical module-preservation score. No error bars applicable.',
 sprintf('Effective PDF minimum font %.2f pt. Cairo Tf-only 1 pt warning reflects transformation; Poppler effective sizes pass.',min(ft$font_size)),
 '120 x 100 mm intentional panel width. R execution validates syntax; style-only inheritance of prior Figure A.'),file.path(out,'methods_QA.txt'))
write.csv(data.frame(file=paths,md5=unname(tools::md5sum(paths))),file.path(out,'input_checksums.csv'),row.names=FALSE)
print(au);print(d)
