# Weighted 2-means of the points (columns of coordinates_t), started from the heaviest ones
coordinates_split <- function(coordinates_t, mass){
    o <- order(-mass)
    io <- 1:length(o)
    io[o] <- 1:length(o)

    storage.mode(coordinates_t) <- "double"
    C<-.Call( "split",
             list(coordinates_t=coordinates_t,
                  order=o - 1L,
                  mass=as.double(mass[o])),
             PACKAGE = "blockmodels" )

    C[io,]
}
