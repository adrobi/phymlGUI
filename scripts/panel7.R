load("chloroplast.RData")
sites <- attr(chloroplast,"index")
aa <- attr(chloroplast,"allLevels")
stopifnot(length(chloroplast)==19, length(sites)==5144, all(tabulate(sites)==attr(chloroplast,"weight")))
writeLines(unlist(Map(function(name,row) c(paste0(">",name),paste0(aa[row[sites]],collapse="")),
    names(chloroplast),unclass(chloroplast))),"chloroplast.fa")
