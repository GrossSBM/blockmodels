
setRefClass("multivariate_model",
    contains = "model",
    fields = list(
        adj = "list",
        nodes_covariates = "list"
    ),
    methods = list(
        postinit = function()
        {
            callSuper()

            if(length(adj)<1)
            {
                stop(paste("The adjacency list must have at least one matrix",
                           "Inanis vacuum est."))
            }

            if(any(vapply(adj, anyNA, logical(1))) && !.self$accepts_NA())
            {
                stop(paste("Missing values (NA) in the adjacency matrices are not supported",
                           "for this multivariate model. They are only supported for scalar",
                           "models (bernoulli, poisson, gaussian, with or without covariates),",
                           "for the bernoulli multiplex models (dependent or independent layers)",
                           "and for the gaussian multivariate model."))
            }

            for(i in 1:length(adj))
            {
                if(!all(dim(adj[[1]])==dim(adj[[i]])) || length(dim(adj[[i]]))!=2)
                {
                    stop(paste("All adjacencies matrix must have the same size"))
                }
                if(membership_name=="SBM" || membership_name=="SBM_sym")
                {
                    if(nrow(adj[[i]])!=ncol(adj[[i]]))
                    {
                        stop(paste("The adjacency matrix",i,"does not have the same number of rows and columns.",
                                   "Furibunda matrix.."))
                    }
                }

                if(membership_name=="SBM_sym")
                {
                    if(isSymmetric(adj[[i]]))
                    {
                        adj[[i]] <<- (adj[[i]]+t(adj[[i]]))/2
                    }
                    else
                    {
                        stop("Adjacency matrix",i,"is not symmetric. You need more coffee.")
                    }
                }
            }

            if (length(nodes_covariates) > 0) {
                if (any(!sapply(nodes_covariates, is.matrix))) {
                    stop(paste("Nodes covariates must be matrices."))
                }

                # TODO add checks for the values of the covariates

                if ((membership_name == "SBM_sym" || membership_name == "SBM")) {
                    if (length(nodes_covariates) > 1) {
                        stop(paste("Multiple nodes covariates given for SBM.", "Should only be a list with one matrix."))
                    }
                    if (nrow(nodes_covariates[["node"]]) != nrow(adj[[1]])) {
                        stop(paste("The number of rows of the node covariates matrix must match the number of nodes."))
                    }
                    if (is.null(names(nodes_covariates)) || names(nodes_covariates) != "node") {
                        stop(paste("For SBM node covariates matrix must be named 'node'."))
                    }
                }
                if (membership_name == "LBM") {
                    if (is.null(names(nodes_covariates))) {
                        stop(paste("For LBM node covariates matrices must be named (row, col) to indicate which nodes the covariates are on."))
                    }
                    if (any(!(names(nodes_covariates) %in% c("row", "col")))) {
                        stop(paste("For LBM node covariates matrices, the names must be either row or col."))
                    }

                    sapply(c("row", "col"), function(dim) {
                        if (dim %in% names(nodes_covariates)) {
                            number_of_nodes <- ifelse(dim == "row", nrow(adj[[1]]), ncol(adj[[1]]))
                            if (nrow(nodes_covariates[[dim]]) != number_of_nodes) {
                                stop(paste0("The number of rows for the ", dim, " nodes covariates matrix must match the number of ", dim, " nodes."))
                            }
                        }
                    })
                }
            }
        },
        number_of_nodes = function() { dim(adj[[1]]) },
        show_network = function()
        {
            paste(nrow(adj[[1]]),"x",ncol(adj[[1]]),"multivariate network in dimention",length(adj))
        },  
        network_to_cc = function() { list(adjacency = adj) },
        accepts_NA = function()
        {
            # TRUE for the models handling missing values in the adjacency matrices
            FALSE
        },
        observed_dyads = function()
        {
            # logical matrix of the dyads used by the model: by default, the
            # dyads observed on all the layers
            Reduce(`&`, lapply(adj, function(a) !is.na(a)))
        },
        check_partially_observed = function()
        {
            # Dependent layers with missing values (the dyads observed on at
            # least one layer are used): each layer must be observed on some
            # dyad, and the dependence between two layers is only identified
            # by the dyads where both are observed
            if(!any(vapply(adj, anyNA, logical(1)))) return(invisible(NULL))
            obs <- lapply(adj, function(a)
            {
                m <- !is.na(a)
                if(membership_name != "LBM") diag(m) <- FALSE
                m
            })
            for(k in seq_along(obs))
            {
                if(!any(obs[[k]]))
                {
                    stop("The layer ", k, " has no observed value",
                         if(membership_name != "LBM") " off the diagonal", ".")
                }
            }
            never <- character(0)
            if(length(obs) > 1)
            {
                for(k1 in 1:(length(obs)-1)) for(k2 in (k1+1):length(obs))
                {
                    if(!any(obs[[k1]] & obs[[k2]])) never <- c(never, paste0("(", k1, ",", k2, ")"))
                }
            }
            if(length(never) > 0)
            {
                warning("The layers ", paste(never, collapse = ", "), " are never observed on the same dyads: ",
                        "their dependence is not identified by the data, and its estimate is arbitrary.",
                        call. = FALSE)
            }
            invisible(NULL)
        },
        data_number = function()
        {
            # The observations are the (observed) dyads, each one carrying a
            # vector of length(adj) values, not the individual entries of each
            # layer: the BIC-like term of the ICL is log(number of dyads).
            mask <- .self$observed_dyads()
            if(membership_name=="SBM")
            {
                return(sum(mask) - sum(diag(mask)))
            }
            if(membership_name=="SBM_sym")
            {
                return((sum(mask) - sum(diag(mask)))/2)
            }
            else
            {
                return(sum(mask))
            }
        },
        split_membership_model = function(Q)
        {
            membership <- memberships[[Q]]
            error <- .self$residual(Q)

            if(membership_name == "SBM" || membership_name == "SBM_sym")
            {
                result <- list()
                blocks <- do.call(c, lapply(error, function(e) list(t(e), e)))
                for(q in 1:Q)
                {
                    sub_classif <- coordinates_split(blocks, membership$Z[,q])
                    Z <- cbind(membership$Z,membership$Z[,q])
                    Z[,q] <- Z[,q]*sub_classif
                    Z[,Q+1] <- Z[,Q+1]*(1-sub_classif)
                    result <- c(result, list(
                            sbm_init(Z, .self$nodes_covariates[["node"]])
                        ))
                }
                return(result)
            }
            if(membership_name == "LBM")
            {

                Q1<-dim(membership$Z1)[2]
                Q2<-dim(membership$Z2)[2]

                split1 <- TRUE
                split2 <- TRUE
                if(length(exploration_direction)!=0)
                {
                    if(Q1<exploration_direction[1] || Q2<exploration_direction[2])
                    {
                        if(Q1/exploration_direction[1] < Q2/exploration_direction[2])
                        {
                            split1 <- TRUE
                            split2 <- FALSE
                        }
                        else
                        {
                            split1 <- FALSE
                            split2 <- TRUE
                        }
                    }
                }

                result <- list()
                if(split1)
                {
                    blocks <- lapply(error, t)
                    for(q in 1:Q1)
                    {
                        sub_classif <- coordinates_split(blocks, membership$Z1[,q])
                        Z1 <- cbind(membership$Z1,membership$Z1[,q])
                        Z1[,q] <- Z1[,q]*sub_classif
                        Z1[,Q1+1] <- Z1[,Q1+1]*(1-sub_classif)
                        result <- c(result, list(
                            lbm_init(Z1, membership$Z2, .self$nodes_covariates[["row"]], .self$nodes_covariates[["col"]])
                            ))
                    }
                }

                if(split2)
                {
                    for(q in 1:Q2)
                    {
                        sub_classif <- coordinates_split(error, membership$Z2[,q])
                        Z2 <- cbind(membership$Z2,membership$Z2[,q])
                        Z2[,q] <- Z2[,q]*sub_classif
                        Z2[,Q2+1] <- Z2[,Q2+1]*(1-sub_classif)
                        result <- c(result, list(
                            lbm_init(membership$Z1, Z2, .self$nodes_covariates[["row"]], .self$nodes_covariates[["col"]])
                            ))
                    }
                }
                return(result)
            }
        },
        provide_init = function(Q)
        {
            return(list())
        },
        plot_obs_pred = function(Q)
        {
        },
        plot_transform = function(x){x}
    )
)


