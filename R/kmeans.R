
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

# k leading eigenvectors (largest eigenvalues, decreasing) of the symmetric matrix L: eigen()
# below n = 2000 (loading RSpectra costs ~85 MB and 0.5 s), RSpectra otherwise
leading_eigenvectors <- function(L, k)
{
    n <- nrow(L)
    k <- min(k, n)
    if(n < 2000 || k > n / 5)
    {
        return(eigen(L, symmetric = TRUE)$vectors[, seq_len(k), drop = FALSE])
    }
    e <- RSpectra::eigs_sym(L, k, which = "LA")
    e$vectors[, order(e$values, decreasing = TRUE), drop = FALSE]
}

