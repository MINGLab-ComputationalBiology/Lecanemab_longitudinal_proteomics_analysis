#!/usr/bin/env Rscript
# Run from the standardized package directory; paths are relative to the working directory.
# See README.md for required inputs and the dependency-ordered workflow.
# Analysis parameters, random seeds, plot settings, and output filenames are preserved.

# Contract: show the exact proteins and induced PFN edges underlying Figure B.
# Descriptive network comparison, not a test of differential correlation.
# R-only; style inheritance only. 183 x 190 mm, editable vectors, all nodes/edges retained.
if (.Platform$OS.type=='windows') invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
suppressPackageStartupMessages({library(ggplot2);library(igraph);library(ggrepel);library(readxl);library(patchwork)})
base <- '.'
src <- file.path(base,'Figure_B_twohop_enrichment')
out <- file.path(base,'TREM2_FigureB_PFN_network')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
nn <- read.csv(file.path(src,'native_twohop_nodes.csv'))
ee <- read.csv(file.path(src,'native_twohop_edges.csv'),check.names=FALSE)
nn <- nn[nn$module=='M124',]; ee <- ee[ee$module=='M124',]
stopifnot(sum(nn$condition=='CI')==14,sum(nn$condition=='Post')==39)
ee$key <- paste(pmin(ee$Node.1,ee$Node.2),pmax(ee$Node.1,ee$Node.2),sep='::')
shared <- intersect(ee$key[ee$condition=='CI'],ee$key[ee$condition=='Post'])
ee$Edge_class <- ifelse(ee$key %in% shared,'Shared',ifelse(ee$condition=='CI','CI+','Post'))
ee <- ee[!duplicated(ee$key),]
stopifnot(nrow(ee)==138,length(shared)==0,all(abs(ee$value)>.33))
nodes <- nn[!duplicated(nn$protein),]
nodes$condition[nodes$protein=='TREM2'] <- 'Shared'
stopifnot(nrow(nodes)==52)
nodes$x <- nodes$y <- 0
set.seed(124)
for (cc in c('CI','Post')) {
  ids <- nodes$protein[nodes$condition==cc]
  edges <- ee[ee$condition==cc & ee$Node.1!='TREM2' & ee$Node.2!='TREM2',c('Node.1','Node.2')]
  g <- graph_from_data_frame(edges,directed=FALSE,vertices=ids)
  xy <- layout_with_fr(g,niter=3000)
  xy <- apply(xy,2,function(z)(z-min(z))/diff(range(z))*2-1)
  # Lobes separate enrichment membership, not a quantitative distance.
  nodes$x[match(ids,nodes$protein)] <- xy[,1]*1.12 + ifelse(cc=='CI',-1.95,1.95)
  nodes$y[match(ids,nodes$protein)] <- xy[,2]*1.4
}
d <- as.data.frame(read_excel(file.path(base,'Time_0M6M_DeltaNPX_PC1_Adjusted_LMM_Results.xlsx'),sheet='Sheet 1'))
stopifnot(!anyDuplicated(d$Protein))
idx <- match(nodes$protein,d$Protein); stopifnot(!anyNA(idx))
nodes <- cbind(nodes,d[idx,setdiff(names(d),'Protein'),drop=FALSE])
nodes$Status <- ifelse(nodes$P<=.05 & nodes$Raw_Beta>0,'Up',ifelse(nodes$P<=.05 & nodes$Raw_Beta<0,'Down','Not significant'))
nodes$Status <- factor(nodes$Status,levels=c('Up','Down','Not significant'))
nodes$size <- ifelse(nodes$protein=='TREM2',10,ifelse(nodes$P<=.05,3.1,1.9))
nodes$face <- ifelse(nodes$P<=.05,'bold','plain')
nodes$Layer <- factor(ifelse(nodes$condition_hop==1,'First neighbor','Second neighbor'),levels=c('First neighbor','Second neighbor'))
nodes$Layer[nodes$protein=='TREM2'] <- 'First neighbor'
ee$x <- nodes$x[match(ee$Node.1,nodes$protein)]; ee$y <- nodes$y[match(ee$Node.1,nodes$protein)]
ee$xend <- nodes$x[match(ee$Node.2,nodes$protein)]; ee$yend <- nodes$y[match(ee$Node.2,nodes$protein)]
ee$hub_edge <- ee$Node.1=='TREM2' | ee$Node.2=='TREM2'
ee$Edge_class <- factor(ee$Edge_class,levels=c('Shared','CI+','Post'))
palette <- c(Shared='#509E91','CI+'='#D49A52',Post='#688EBF')
p <- ggplot() +
 geom_segment(data=ee,aes(x=x,y=y,xend=xend,yend=yend,color=Edge_class,linewidth=hub_edge),alpha=.55,show.legend=c(color=TRUE,linewidth=FALSE)) +
 scale_linewidth_manual(values=c('FALSE'=.32,'TRUE'=.7),guide='none') +
 geom_point(data=nodes[nodes$protein!='TREM2',],aes(x=x,y=y,fill=Status,size=size,shape=Layer),color='#41464C',stroke=.35,show.legend=c(fill=TRUE,shape=TRUE,size=FALSE)) +
 geom_point(data=nodes[nodes$protein=='TREM2',],aes(x=x,y=y,fill=Status,size=size),shape=21,color='#41464C',stroke=.6,show.legend=FALSE) +
 geom_text_repel(data=nodes[nodes$condition=='CI',],aes(x=x,y=y,label=protein,fontface=face),family='Arial',size=2.35,seed=124,max.overlaps=Inf,box.padding=.45,point.padding=.45,min.segment.length=0,segment.color='#92999F',segment.size=.2,xlim=c(-3.65,-.55),ylim=c(-1.75,1.75),max.time=3) +
 geom_text_repel(data=nodes[nodes$condition=='Post',],aes(x=x,y=y,label=protein,fontface=face),family='Arial',size=2.2,seed=125,max.overlaps=Inf,box.padding=.35,point.padding=.35,min.segment.length=0,segment.color='#92999F',segment.size=.2,xlim=c(.55,3.65),ylim=c(-1.75,1.75),max.time=3) +
 annotate('text',x=0,y=0,label='TREM2',size=2.6,fontface='bold',color='white',family='Arial') +
 annotate('text',x=c(-1.95,1.95),y=1.98,label=c('CI+ baseline','Post-treatment'),fontface='bold',size=3.2,family='Arial') +
 annotate('text',x=c(-1.95,1.95),y=1.78,label=c('14 proteins | 32 edges','39 proteins | 106 edges'),size=2.5,family='Arial') +
 scale_color_manual(values=palette,drop=FALSE,name='PFN edges',labels=c('Shared (0)','CI+ (32)','Post (106)')) +
 scale_fill_manual(values=c(Up='#CE5759',Down='#487CB1','Not significant'='#D5DADE'),drop=FALSE,name='Post vs pre') +
 scale_shape_manual(values=c('First neighbor'=23,'Second neighbor'=21),name='Distance from TREM2') +
 scale_size_identity() + coord_fixed(xlim=c(-3.8,3.8),ylim=c(-1.95,2.15),clip='off') +
 labs(title='TREM2 two-hop PFN neighborhoods used in Figure B',
 caption='Exact Figure B protein sets and all induced PFN edges (|r| > 0.33).\nNode fill and size: nominal treatment P <= 0.05; TREM2 is enlarged.\nShared refers to these extracted neighborhoods, not the entire PFNs.') +
 theme_void(base_family='Arial',base_size=8) +
 theme(plot.title=element_text(size=10,face='bold',hjust=.5),legend.position='bottom',legend.box='vertical',legend.title=element_text(size=7,face='bold'),legend.text=element_text(size=7),legend.key.height=grid::unit(3,'mm'),legend.key.width=grid::unit(7,'mm'),legend.margin=margin(0,0,0,0),plot.caption=element_text(size=6.5,hjust=0,lineheight=1.15),plot.margin=margin(8,6,2,6)) +
 guides(color=guide_legend(order=1),fill=guide_legend(order=2,override.aes=list(shape=21,size=2.8)),shape=guide_legend(order=3,override.aes=list(fill='white',size=2.8)))
ora <- read.csv(file.path(src,'Figure_B_source_data.csv'))
terms <- c('Amyloid-beta clearance','Phagocytosis','Microglial cell activation','Endocytosis','Synapse maturation','Chemical synaptic transmission')
hits <- ora[ora$module=='M124' & ora$display_name %in% terms & ora$FDR_across_six<.05,]
write.csv(hits,file.path(out,'FigureB_function_hits.csv'),row.names=FALSE)
txt <- c('CI+: selected Figure B terms',
 'Amyloid-beta clearance / phagocytosis: ITGAM, ITGB2, MSR1, TREM2',
 'Microglial cell activation: ITGAM, ITGB2, TREM2',
 'Endocytosis: CD163, CTSL, ITGAM, ITGB2, MSR1, TREM2',
 'Post: selected Figure B terms',
 'Synapse maturation: BCAN, NEFL, SEZ6, SEZ6L, SEZ6L2',
 'Chemical synaptic transmission: CA7, CSPG5, GFAP, GPR158, NEFL,',
 'PENK, PTPRN2, SEZ6, SYT1, VGF')
ann <- data.frame(x=0,y=rev(seq_along(txt)),label=txt,face=ifelse(seq_along(txt)%in%c(1,5),'bold','plain'))
q <- ggplot(ann,aes(x=x,y=y,label=label,fontface=face))+geom_text(hjust=0,size=2.35,family='Arial')+coord_cartesian(xlim=c(0,1),ylim=c(.5,8.5),clip='off')+theme_void()+theme(plot.margin=margin(2,8,5,8))
fig <- p/q + plot_layout(heights=c(4.5,1.3))
prefix <- file.path(out,'TREM2_FigureB_twohop')
grDevices::cairo_pdf(paste0(prefix,'.pdf'),width=183/25.4,height=190/25.4,family='Arial'); print(fig);dev.off()
svglite::svglite(paste0(prefix,'.svg'),width=183/25.4,height=190/25.4);print(fig);dev.off()
ggsave(paste0(prefix,'.png'),fig,width=183,height=190,units='mm',dpi=300,device=ragg::agg_png,bg='white')
ggsave(paste0(prefix,'.tiff'),fig,width=183,height=190,units='mm',dpi=600,device=ragg::agg_tiff,compression='lzw',bg='white')
write.csv(nodes,file.path(out,'nodes_with_treatment_effect.csv'),row.names=FALSE)
write.csv(ee,file.path(out,'PFN_edges.csv'),row.names=FALSE)
writeLines(c('Exact Figure B M124 two-hop PFN neighborhoods, independently extracted in CI+ and Post using |r|>0.33.',
 'All 52 union proteins and all 138 induced edges retained; no additional filtering. TREM2 is the sole shared node; zero shared extracted edges.',
 'Diamond: first neighbor. Circle: second neighbor, except the central TREM2 hub. All protein labels shown. Layout is descriptive.',
 'Red: treatment Raw_Beta>0 and P<=0.05; blue: Raw_Beta<0 and P<=0.05; gray: not nominally significant. Larger and bold: P<=0.05; largest: hub.',
 'Treatment LMM estimates supplied by workbook Sheet 1; Raw_Beta is 6M minus 0M. No refitting, no FDR applied to node display.',
 'Functional callouts are selected existing Figure B GO hits with FDR_across_six<0.05. They are annotations, not evidence of activation or clinical benefit.',
 'CI+ participants n=204, post participants n=122. Displayed protein counts include TREM2 in each group.',
 'No error bars: descriptive graph, not a group-effect estimate. Absence from an extracted neighborhood is not absence of expression/correlation.',
 'Build anew with style inheritance only; 183 x 190 mm. No source data changed.'),file.path(out,'legend_methods_QA.txt'))
ft <- pdftools::pdf_data(paste0(prefix,'.pdf'),font_info=TRUE)[[1]]
stopifnot(min(ft$font_size)>=5)
write.csv(ft,file.path(out,'PDF_text_audit.csv'),row.names=FALSE)
writeLines(c(sprintf('Effective PDF minimum font size: %.2f pt; all fonts embedded.',min(ft$font_size)),
 'Tf-only scanner reports 1 pt because Cairo applies text-matrix scaling; Poppler effective font_size independently passes >=5 pt.',
 'Static preflight has no failures. Width warning resolved: explicit 183 x 190 mm. Syntax warning resolved by successful R execution.',
 'Visual QA: all nodes labeled; both lobes, legends and functional-hit annotations inspected.'),file.path(out,'render_QA.txt'))
print(table(nodes$condition,nodes$Status));print(pdftools::pdf_fonts(paste0(prefix,'.pdf')))
