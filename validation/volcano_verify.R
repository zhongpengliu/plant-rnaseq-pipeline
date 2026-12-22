# Edge cases independent of the fitted model and external annotation databases.
source("scripts/volcano.R")
where <- tempfile("volcano tables ")
dir.create(where)
plan <- list(kind="single", method="gsea", source="eggnog5", collection="GO_BP",
             contrast="001", definition="48h / 0h in genotype=A", count=2L,
             alpha=.05, out=where, table=file.path(where,"input.tsv"))
terms <- data.frame(
  pathway=c("0003","0002","0001","0004","0005","Z","negative","zero","untested","bad-effect"),
  term_name=c("Equal","Equal","NA", "Not significant", "Edge", "Long title", "Negative", ".", "NA","NA"),
  NES=c(2, 2, .001, 8, -8, -3, -.002, 0, 1, Inf),
  padj=c(.001,.001,.001,.051,.05,0,.04,.0001,NA,.01),
  pval=rep(.000001,10))
write_tsv(terms,plan$table)
item <- volcano_data(plan)
stopifnot(item$stat$tested == 8, item$stat$excluded==2, item$stat$positive==3, item$stat$negative==2,
          item$stat$other==3, item$stat$floored==1, item$stat$labels==4,
          all(is.finite(item$points$score)), max(item$points$score)==300,
          identical(item$labels$id,c("Z","negative","0002","0003")),
          identical(item$labels$label[3:4], c("Equal [0002]","Equal [0003]")),
          item$labels$adjusted_p[1]==0)
plan$count <- 8L
full <- volcano_data(plan)
stopifnot(full$labels$name[full$labels$id=="0001"]=="0001",
          all(c("0001","negative") %in% full$labels$id),
          !any(c("0005","zero","bad-effect","untested") %in% full$labels$id))
style <- list(font_family="sans",font_size=9,dpi=100)
draw_single(plan,style)
read_out <- function(name) read_tsv(file.path(where,paste0("volcano.",name,".tsv")))
stopifnot(nrow(read_out("labels"))==5, read_out("summary")$floored=="1")
plan$count <- 0L
blank <- volcano_data(plan)
stopifnot(!nrow(blank$labels), identical(full$points,blank$points))

# Missing adjusted values, exact alpha, zero score, no rows, no significant sets.
plan$count <- 4L
for (tt in list(terms[9:10,],terms[0,],terms[c(4,5,8),])) {
  write_tsv(tt,plan$table)
  draw_single(plan,style)
  stopifnot(nrow(read_out("labels"))==0, read_out("summary")$positive=="0",
            read_out("summary")$negative=="0", file.size(file.path(where,"volcano.svg"))>900)
}
terms$NES[10] <- 1
gsva <- data.frame(pathway=terms$pathway, term_name=terms$term_name, logFC=terms$NES/100,
                   adj.P.Val=terms$padj, P.Value=terms$pval, contrast="001",
                   collection="GO_BP", annotation_source="eggnog5")
plan$method <- "gsva"
write_tsv(gsva, plan$table)
limma <- volcano_data(plan)
stopifnot(limma$stat$positive==4, limma$stat$negative==2,
          all(abs(limma$labels$effect)<1), !any(limma$labels$id=="0005"))
expect_bad <- function(df) {
  write_tsv(df, plan$table)
  stopifnot(inherits(try(volcano_data(plan),silent=TRUE),"try-error"))
}
expect_bad(transform(gsva, contrast="01"))
expect_bad(transform(gsva, annotation_source="eggnog7"))
expect_bad(transform(gsva, adj.P.Val=1.12))
expect_bad(transform(gsva, logFC="not numeric"))
expect_bad(rbind(gsva,gsva[1,]))
expect_bad(gsva[,names(gsva)!="adj.P.Val"])

# Multiple tied values, long labels and shared axes with an empty panel.
for (n in 1:8) {
  for (position in c(0, .5, 1)) {
    slots <- volcano_label_y(rep(position,n), .214, .757, .075)
    stopifnot(all(slots>=.214-1e-10 & slots<=.757+1e-10),all(diff(slots)>.0749))
  }
}
plan$count <- 8L
n <- 16L
long <- data.frame(pathway=sprintf("set%04d",seq_len(n)),
                   term_name=paste(strrep("response to a long pathway title ",4),seq_len(n)),
                   logFC=rep(c(-1,1), each=8), adj.P.Val=.0002, P.Value=.00001,
                   contrast="001", collection="GO_BP", annotation_source="eggnog5")
write_tsv(long,plan$table)
draw_single(plan,style)
stopifnot(setequal(read_out("labels")$name,long$term_name))
limits <- volcano_axes(list(volcano_data(plan),item))
stopifnot(limits$x>=8, limits$y>=300)
paper_device(file.path(where,"wrap.pdf"),style,140,90,function() {
  grid::grid.newpage()
  font <- grid::gpar(fontfamily="sans",fontsize=9,fontface="bold")
  label <- "Flavonoid biosynthesis"
  width <- grid::convertWidth(grid::grobWidth(grid::textGrob(label,gp=font)), "mm", valueOnly=TRUE)
  stopifnot(identical(volcano_fit(label, width-.3, font, 3L), "Flavonoid\nbiosynthesis"))
})
message("PASS volcano adjusted-P boundaries, directions, ties, long names, display floor and missing results")
