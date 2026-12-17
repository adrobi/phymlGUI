# Input archives pinned and checked by validate_empirical.py. Base R only.
load("woodmouse.rda")
stopifnot(identical(dim(woodmouse), c(15L,965L)))
codes <- c("136"="A","40"="C","72"="G","24"="T","240"="N")
saveFA <- function(names, seqs, filename) {
  stopifnot(!anyDuplicated(names), !anyNA(unlist(seqs)))
  writeLines(unlist(Map(function(name,s) c(paste0(">", name), paste0(s, collapse="")),
                        names,seqs)), filename)
}
saveFA(rownames(woodmouse), lapply(seq_len(nrow(woodmouse)), function(i)
  codes[as.character(as.integer(woodmouse[i,]))]), "woodmouse.fa")
load("yeast.RData")
sites <- attr(yeast,"index")$index
states <- toupper(attr(yeast,"allLevels"))
stopifnot(length(sites)==127026, length(yeast)==8,
          all(tabulate(sites)==attr(yeast,"weight")))
saveFA(names(yeast), lapply(unclass(yeast), function(row) states[row[sites]]), "yeast.fa")
