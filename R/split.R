# Weighted 2-means of the points, started from the heaviest ones; point i is the concatenation
# of the columns i of the blocks (matrices with one column per point)
coordinates_split <- function(blocks, mass){
    o <- order(-mass)
    io <- 1:length(o)
    io[o] <- 1:length(o)

    blocks <- lapply(blocks, function(b) { if(!is.double(b)) storage.mode(b) <- "double"; b })
    C<-.Call( "split",
             list(blocks=blocks,
                  order=o - 1L,
                  mass=as.double(mass[o])),
             PACKAGE = "blockmodels" )

    C[io,]
}
