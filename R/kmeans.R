
blockmodelskmeans <- function(coordinates,k)
{

    n <- dim(coordinates)[1]
    dim <- dim(coordinates)[2]

    if(k==1)
    {
        return(c(matrix(1,n,1)))
    }

    # farthest points as seeds, without the n x n distance matrix
    choosen <- .Call("farthest_points", coordinates, k, PACKAGE = "blockmodels")

    centroids <- coordinates[choosen,]

    #kmeans(coordinates,centroids,iter.max=n)$cluster;
    classif <- .Call("kmeans",
                     coordinates,
                     centroids,
                     PACKAGE="blockmodels")
    return(as.vector(1+classif))

}

