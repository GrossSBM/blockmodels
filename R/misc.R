
matrixplot <- function(x,colorbar=FALSE,xlab="",ylab="",title=NULL,rowlabels=NULL,collabels=NULL)
{
    if(is.null(rowlabels))
    {
        rowlabels <- rownames(x)
    }

    if(is.null(collabels))
    {
        collabels <- colnames(x)
    }

    if(is.null(rowlabels))
    {
        rowlabels<-1:nrow(x)
    }

    if(is.null(collabels))
    {
        collabels<-1:ncol(x)
    }

    inds <- nrow(x):1

    image(1:ncol(x),1:nrow(x),as.matrix(t(x)[,inds]),xlab=xlab,ylab=ylab,axes=FALSE,col=hsv(0,0,1-(0:99)/99,1))

    if(!is.null(title))
    {
        title(main=title)
    }

    axis(BELOW<-1, at=1:ncol(x),labels=collabels)
    axis(LEFT<-2, at=1:nrow(x),labels=rowlabels[inds])
}   

# membership object; class generators cached (getRefClass is slow)
membership_generators <- new.env(parent = emptyenv())
new_membership <- function(name, ...)
{
    generator <- membership_generators[[name]]
    if(is.null(generator))
    {
        generator <- methods::getRefClass(name)
        assign(name, generator, envir = membership_generators)
    }
    generator$new(...)
}

# ICL penalty of the memberships Z (one row of coefficients per covariate, or none)
membership_penalty <- function(Z, coefficients)
{
    p <- if(length(coefficients) > 0) nrow(coefficients) else 1
    p * (ncol(Z) - 1) * log(nrow(Z))
}

# ICL penalty and size (Q, or sqrt(Q1 Q2) for LBM) of memberships returned by the C++
cc_ICL_penalty <- function(cc)
{
    if(is.null(cc$Z1)) membership_penalty(cc$Z, cc$B)
    else membership_penalty(cc$Z1, cc$B) + membership_penalty(cc$Z2, cc$G)
}
cc_size <- function(cc)
{
    if(is.null(cc$Z1)) ncol(cc$Z) else sqrt(ncol(cc$Z1) * ncol(cc$Z2))
}

# Initializations are the lists given to the C++ (as to_cc() of a membership), not objects
sbm_init <- function(Z, nodes_covar = NULL)
{
    init <- list(Z = Z)
    if(length(nodes_covar) > 0) init$nodes_covariates <- nodes_covar
    init
}
lbm_init <- function(Z1, Z2, row_covar = NULL, col_covar = NULL)
{
    init <- list(Z1 = Z1, Z2 = Z2)
    if(length(row_covar) > 0) init$row_covariates <- row_covar
    if(length(col_covar) > 0) init$col_covariates <- col_covar
    init
}
init_digest <- function(init)
{
    if(is.null(init$Z1)) digest::digest(order_round_matrix(init$Z), algo = "sha256")
    else digest::digest(list(order_round_matrix(init$Z1), order_round_matrix(init$Z2)), algo = "sha256")
}

# indicator matrix of a classification
classif_matrix <- function(classif)
{
    classif <- as.numeric(factor(classif))
    Z <- matrix(0, nrow = length(classif), ncol = max(classif))
    Z[cbind(seq_along(classif), classif)] <- 1
    Z
}

order_round_matrix <- function(x)
{
    floor(10*as.matrix(x[,order(colSums(x),decreasing=T)]))
}

cumtime <- function()
{
    sum(
        sapply(
            strsplit(
                system(
                    'cat /proc/$PPID/stat | cut -d " " -f 14-17',
                    intern=TRUE
                ),
                ' '
            ),
            strtoi
        )
    )
}

softmax_rows <- function(x)
{
    x_shift <- x - apply(x, 1, max)
    ex <- exp(x_shift)
    ex / rowSums(ex)
}

membership_compute_alpha <- function(Z, covariates, coefficients)
{
    if (length(covariates) > 0 && length(coefficients) > 0)
    {
        return(softmax_rows(covariates %*% coefficients))
    }

    colMeans(Z)
}

install_membership_alpha_binding <- function(object_env, binding_name, z_field, covariates_field, coefficients_field)
{
    if (!exists(binding_name, envir = object_env, inherits = FALSE))
    {
        makeActiveBinding(
            binding_name,
            function(value)
            {
                if (!missing(value))
                {
                    stop(paste(binding_name, "is read-only"))
                }

                Z <- get(z_field, envir = object_env)
                covariates <- get(covariates_field, envir = object_env)
                coefficients <- get(coefficients_field, envir = object_env)

                membership_compute_alpha(Z, covariates, coefficients)
            },
            object_env
        )
    }
}

# Expected adjacency of a bernoulli model with covariates, with posterior
# probabilities Z1 (rows) and Z2 (columns):
#   sum_{q,l} Z1[i,q] Z2[j,l] sigmo(m[q,l] + B[i,j])
# sigmo(m + B) = 1/(1 + exp(-m)*exp(-B)), so exp() is computed once per entry.
bernoulli_covariates_prediction <- function(Z1, Z2, m, B)
{
    expB <- exp(-B)
    expm <- exp(-m)
    P <- matrix(0, nrow(B), ncol(B))
    for(l in seq_len(ncol(Z2)))
    {
        A <- 0
        for(q in seq_len(ncol(Z1)))
        {
            A <- A + Z1[,q] / (1 + expm[q,l] * expB)
        }
        P <- P + A * rep(Z2[,l], each = nrow(B))
    }
    P
}
