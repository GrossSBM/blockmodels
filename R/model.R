
setRefClass("model",
    fields = list(
        model_name = "character",       # e.g. "bernoulli"
        membership_name = "character",  # e.g. "SBM"

        autosave = "character", # autosave filename

        # digests are used here
        digest_already_tried = "list",     # initialization already tried
        digest_already_quality_computed = "list", 
                                           # initialization with quality already
                                           # computed each value is a list with
                                           # two members, first the digest,
                                           # second, the value
        digest_already_splitted = "list",
        digest_already_merged = "list",

        exploration_factor = "numeric",
        explore_max = "numeric",
        explore_min = "numeric",
        exploration_direction = "numeric",
        memberships = "list",           # found memberships,
        model_parameters = "list",         # found model parameters
        PL = "numeric",                 # Pseudo liklihood of found models
        H = "numeric",                  # Entropy of found models
        ICL = "numeric",                # ICL of found models
        precomputed = "list",
        last_reinitialization_effort = "numeric",
        verbosity = "numeric",
        plotting = "character",
        plotting_data = "list",

        # profiling
        profiling = "numeric",
        profiling_active = "logical",
        profiling_t = "numeric",

        ncores = "numeric",

        network_cache = "ANY", # network built once in C++ (external pointer)
        log_n_data_cache = "numeric" # log(data_number()), O(n^2)
    ),
    methods = list(
        postinit = function()
        {
            if(membership_name != 'SBM'
               &&
               membership_name != 'SBM_sym'
               &&
               membership_name != 'LBM'
               )
            {
                stop(paste('Membership',membership_name,'unknown. Are you drunk?'))
            }
            if(membership_name != 'LBM' && length(exploration_direction) != 0)
            {
                stop(paste('Exploration direction can not be used with',membership_name,'. Stop trying stupid things.'))
            }
            if(length(exploration_direction) != 0)
            {
                if(
                   length(exploration_direction) != 2
                   ||
                   exploration_direction[1]<1
                   ||
                   exploration_direction[2]<1
                  )
                {
                    stop('Invalid exploration_direction.')
                }
            }
            if(length(verbosity)==0)
            {
                verbosity<<-6
            }

            if(length(profiling_active)==0)
            {
                profiling_active<<-FALSE
            }

            if(length(autosave)==0)
            {
                autosave<<-""
            }

            if(length(exploration_factor)==0)
            {
                exploration_factor <<- 1.5
            }

            if(length(explore_max)==0)
            {
                explore_max <<- Inf
            }

            if(length(explore_min)==0)
            {
                explore_min <<- 4
            }

            if(length(ncores)==0)
            {
                ncores <<- default_ncores()
            }
        },
        save_now = function()
        {
            if(nzchar(autosave)>0)
            {
                saveRDS(.self,file=autosave)
            }
        },
        tic = function()
        {
            if(profiling_active)
            {
                profiling_t<<-cumtime()
            }
        },
        toc = function(field)
        {
            if(profiling_active)
            {
                t2 <- cumtime()
                if(is.na(profiling[field]))
                {
                    profiling[field] <<- 0
                }
                profiling[field] <<- profiling[field] + t2 - profiling_t
                profiling_t <<-t2
            }
        },
        say = function(level,...)
        {
            if(level<=verbosity)
            {
                if(level>1)
                {
                    for(i in 2:level)
                    {
                        cat("    ")
                    }
                }
                cat("-> ")
                cat(paste(...))
                cat("\n")
            }
        },
        estimate = function(reinitialization_effort=1)
        {
            single_threaded_blas()
            if(!any(last_reinitialization_effort==reinitialization_effort))
            {
                digest_already_splitted <<- list()
                digest_already_merged <<- list()
                last_reinitialization_effort<<-reinitialization_effort
                changing_effort <- TRUE
            }
            else
            {
                changing_effort <- FALSE
            }
            
            if(length(memberships)==0)
            {
                if(membership_name=="LBM")
                {
                    say(1,"Estimation for 2 groups (1+1)")
                    n <- .self$number_of_nodes()
                    do_with_inits(
                        list(lbm_init(matrix(1, n[1], 1), matrix(1, n[2], 1),
                                      .self$nodes_covariates[["row"]], .self$nodes_covariates[["col"]])),
                        Q = 2, reinitialization_effort = reinitialization_effort)
                }
                else
                {
                    say(1,"Estimation for 1 groups")
                    do_with_inits(
                        list(sbm_init(matrix(1, .self$number_of_nodes()[1], 1), .self$nodes_covariates[["node"]])),
                        1,reinitialization_effort)

                }
            }

            .self$precompute()

            l<-TRUE
            n<-1
            while(l)
            {
                say(1,"Pass",n)

                say(2,"With ascending number of groups")
                ra<-.self$estim_ascend(reinitialization_effort,changing_effort)

                say(2,"With descending number of groups")
                rb<-.self$estim_descend(reinitialization_effort)

                l<-ra||rb
                n<-n+1
                changing_effort<-FALSE
            }
        },

        # runs the EM from the given partitions (vectors of labels; list(rows, columns) for LBM),
        # keeps each fit if it improves the ICL, then explores again from the new fits
        add_inits = function(partitions, reinitialization_effort = 1, explore = TRUE)
        {
            n <- .self$number_of_nodes()
            check <- function(p, size, what)
            {
                if(!is.atomic(p) || length(p) != size || anyNA(p))
                    stop("add_inits: each partition of the ", what, " must be a vector of length ",
                         size, " without missing values.", call. = FALSE)
                classif_matrix(p)
            }
            if(membership_name == "LBM")
            {
                if(length(partitions) == 2 && is.atomic(partitions[[1]])) partitions <- list(partitions)
                inits <- lapply(partitions, function(p)
                {
                    if(!is.list(p) || length(p) != 2)
                        stop("add_inits: each partition must be a list (rows, columns) of two vectors.", call. = FALSE)
                    lbm_init(check(p[[1]], n[1], "rows"), check(p[[2]], n[2], "columns"),
                             .self$nodes_covariates[["row"]], .self$nodes_covariates[["col"]])
                })
                Qs <- vapply(inits, function(i) ncol(i$Z1) + ncol(i$Z2), 0)
            }
            else
            {
                if(is.atomic(partitions)) partitions <- list(partitions)
                inits <- lapply(partitions, function(p)
                    sbm_init(check(p, n[1], "nodes"), .self$nodes_covariates[["node"]]))
                Qs <- vapply(inits, function(i) ncol(i$Z), 0)
            }
            if(max(Qs) > explore_max)
                stop("add_inits: a partition has more blocks than explore_max.", call. = FALSE)

            # the models are indexed by Q: explore up to max(Qs) first
            if(length(ICL) < max(Qs))
            {
                old_min <- explore_min
                explore_min <<- max(old_min, Qs)
                on.exit(explore_min <<- old_min, add = TRUE)
                .self$estimate(reinitialization_effort)
            }
            for(Q in sort(unique(Qs)))
            {
                .self$do_with_inits(inits[Qs == Q], Q, reinitialization_effort)
            }
            if(explore)
            {
                .self$estimate(reinitialization_effort)
            }
            invisible(.self)
        },

        estim_ascend = function(reinitialization_effort,changing_effort)
        {
            
            if(membership_name=="LBM")
            {
                Q <- 2
            }
            else
            {
                Q <- 1
            }
            
            Q_without_ICL <- max(length(ICL),explore_min)
            Q_stop <- explore_max

            ret<-FALSE
            while(Q<Q_stop && (which.max(ICL)*exploration_factor>length(ICL) || Q<Q_without_ICL))
            {
                Q<-Q+1

                say(3,"For",Q,"groups")
                say(4,'Selecting initialization')

                if(Q>length(ICL) || changing_effort)
                {
                    say(5,"Init from spectral clustering")

                    tic()
                     
                    inits <- .self$provide_init(Q)

                    toc('init_SC')
                    
                }
                else
                {
                    inits <- list()
                }

                say(5,"Init from splitting groups from",Q-1,"groups")
               
                tic() 
                
                inits <- c(inits,.self$split_membership(Q-1))

                toc('init_split')

                if(length(inits)>0)
                {
                    r<-.self$do_with_inits(inits,Q,reinitialization_effort)
                    ret<-ret||r
                }
                else
                {
                    say(4,"already done")
                    if(Q>length(ICL))
                    {
                        break
                    }
                }
            }
            return(ret)
        },

        estim_descend = function(reinitialization_effort)
        {
            ret<-FALSE
            if(membership_name=="LBM")
            {
                Qmin <- 2
            }
            else
            {
                Qmin <- 1
            }
            if(length(ICL)<=Qmin+1)
            {
                return(FALSE)
            }

            for(Q in seq(length(ICL)-1,Qmin+1))
            {
                say(3,"For",Q,"groups")
                say(4,"Selecting intializations")
                say(5,"Init from merging groups from",Q+1,"groups")

                tic()

                inits <- merge_membership(memberships[[Q+1]])

                toc('init_merges')                

                if(length(inits)>0)
                {
                    r<-.self$do_with_inits(inits,Q,reinitialization_effort)
                    ret<-ret||r
                }
                else
                {
                    say(4,"Already done")
                }

            }
            return(ret)
        },

        do_with_inits = function(inits,Q,reinitialization_effort)
        {
            say(5,length(inits),"initializations provided")

            tic()
            
            digests <- vapply(inits, init_digest, "")
            filter <- !(digests %in% unlist(digest_already_tried))

            toc('estimation_already_tried')            

            nb_init_max <- floor(1+4*reinitialization_effort*sqrt(Q))

            say(5,length(inits)-sum(filter),"initializations already used")
            
            if(length(inits)>nb_init_max)
            {
                say(5,'Computing intializations quality')
                quality<-.self$membership_init_quality(inits, digests)
                seuil <- (-sort(-quality))[nb_init_max]
                filter <- filter & (quality >= seuil)
            }

            inits <- inits[filter]
            digests <- digests[filter]

            say(4,"Estimation with",length(inits),"initializations")

            ret<-FALSE

            
            if(length(inits)>0)
            {

                tic()

                .self$network_ptr() # before forking: shared by the workers
                results<-parallel_lapply(
                    inits,
                    .self$do_one_estim,
                    mc.cores=ncores,
                    verbose=(verbosity>4))

                toc('estimation_run')

                good <- FALSE

                log_n_data <- .self$log_data_number()
                ICLs <- sapply(results, function(r){
                            r$PL - .5*(.self$model_penalty(r$model) + cc_ICL_penalty(r$membership))
                      })

                if(length(ICL)>=Q)
                {

                    if(ICL[Q]<max(ICLs))
                    {
                        good <- TRUE
                    }
                }
                else
                {
                    good <- TRUE
                }
               
                toc('estimation_computation_ICL')

                xQ <- sapply(results, function(r) cc_size(r$membership))
                plotting_data$xQ <<- c(plotting_data$xQ,xQ)
                plotting_data$ICL <<- c(plotting_data$ICL,ICLs)

                toc('updating_plotting_data')

                digest_already_tried <<- c(digest_already_tried, as.list(digests))
                
                toc('estimation_adding_already_tried')

                if(good)
                {
                    
                    say(5,"Better ICL criterion found")
                    say(6,"new ICL:",max(ICLs))
                    say(6,"old ICL:",ICL[Q])
                    

                    kmax<-which.max(ICLs)

                    r<-results[[kmax]]
                    memberships[[Q]] <<- new_membership(membership_name, from_cc=r$membership)
                    if(membership_name=="LBM")
                    {
                        say(5,memberships[[Q]]$show_short())
                    }

                    model_parameters[[Q]] <<- r$model
                    PL[Q] <<- r$PL
                    H[Q] <<- r$H
                    ICL[Q] <<- r$PL - .5*(.self$model_penalty(r$model) + memberships[[Q]]$ICL_penalty())
                    ret<-TRUE

                    toc('estimation_saving_goods')



                
                }
                else
                {
                    say(5,"Useless, no better ICL criterion found")
                    say(6,"better ICL found:",max(ICLs))
                    say(6,"old ICL:",ICL[Q])
                }
                
                tic()

                plot_type<-0
                if(length(plotting)==0)
                {
                    plot_type<-1
                }
                else
                {
                    if(nzchar(plotting))
                    {
                        plot_type<-2
                    }
                }

                if(plot_type>0)
                {
                    if(plot_type==2)
                    {
                        pdf(plotting)
                    }
                    if(membership_name=="LBM")
                    {
                        xlab<-"gemetrical_mean (Q1,Q2)"
                        xQ<-sapply(memberships[2:length(ICL)],function(m){
                                   sqrt(ncol(m$Z1)*ncol(m$Z2))})
                        yICL<-ICL[2:length(ICL)]
                    }
                    else
                    {
                        xlab<-"Q"
                        xQ<-1:length(ICL)
                        yICL<-ICL
                    }
                    par(bty="l")
                    if(max(xQ)<=4)
                    {
                        ylim <- range(yICL)
                    }
                    else
                    {
                        ylim <- range(yICL[xQ>=2])
                    }

                    plot(
                        x=plotting_data$xQ,
                        y=plotting_data$ICL,
                        xlab=xlab,
                        ylab="ICL",
                        ylim=ylim,
                        pch=19
                    )
                    o<-order(xQ)
                    points(x=xQ[o],y=yICL[o],pch=19,col="red")
                    if(plot_type==2)
                    {
                        dev.off()
                    }
                }

            }

            .self$save_now()

            return(ret)
        },

        membership_init_quality = function(inits, digests = vapply(inits, init_digest, ""))
        {
            tic()

            quals <- vapply(digests, function(d)
                {
                    qual <- digest_already_quality_computed[[d]]
                    if(is.null(qual)) NA_real_ else qual
                }, 0, USE.NAMES = FALSE)
           
            toc('quality_already_computed') 
            
            
            if(any(is.na(quals)))
            {
                inits<-inits[is.na(quals)]
                digests<-digests[is.na(quals)]

                .self$network_ptr() # before forking: shared by the workers
                log_n_data <- .self$log_data_number()
                naquals<- simplify2array(
                    parallel_lapply(
                        inits,
                        function(membership_init)
                        {
                            

                            r <- dispatcher(membership_name,
                                            membership_init,
                                            model_name,
                                            .self$network_ptr(),
                                            FALSE)

                            r$PL - .5*(.self$model_penalty(r$model) + cc_ICL_penalty(r$membership))
                        },
                        mc.cores=ncores,
                        verbose=(verbosity>4)
                    )
                )

                for(i in 1:length(inits))
                {
                    digest_already_quality_computed[[digests[i]]] <<- naquals[i]
                }

                quals[is.na(quals)] <- naquals
           
                toc('quality_computation') 
            }
            return(quals)
        },

        do_one_estim = function(membership_init)
        {
            return(
                dispatcher(membership_name,
                    membership_init,
                    model_name,
                    .self$network_ptr(),
                    TRUE)
                )
        },
        log_data_number = function()
        {
            if(length(log_n_data_cache) == 0)
            {
                log_n_data_cache <<- log(.self$data_number())
            }
            log_n_data_cache
        },
        network_ptr = function()
        {
            # nil after deserialization (autosave): rebuilt
            if(!inherits(network_cache, "externalptr") || identical(network_cache, new("externalptr")))
            {
                network_cache <<- .Call("make_network", model_name, .self$network_to_cc(),
                                        PACKAGE = "blockmodels")
            }
            network_cache
        },
        split_membership = function(Q)
        {
            d<-memberships[[Q]]$digest()
            if(any(sapply(digest_already_splitted,function(x){x==d})))
            {
                return(list())
            }
            else
            {
                splitted_membership<-.self$split_membership_model(Q)
                digest_already_splitted <<- c(digest_already_splitted,list(d))
                return(splitted_membership)
            }
        },
        merge_membership = function(membership)
        {
            d<-membership$digest()
            if(any(sapply(digest_already_merged,function(x){x==d})))
            {
                return(list())
            }
            else
            {
                if(membership_name == "LBM")
                {

                    Q1<-dim(membership$Z1)[2]
                    Q2<-dim(membership$Z2)[2]

                    merge1 <- TRUE
                    merge2 <- TRUE
                    if(length(exploration_direction)!=0)
                    {
                        if(Q1>exploration_direction[1] || Q2>exploration_direction[2])
                        {
                            if(Q1/exploration_direction[1] > Q2/exploration_direction[2])
                            {
                                merge1 <- TRUE
                                merge2 <- FALSE
                            }
                            else
                            {
                                merge1 <- FALSE
                                merge2 <- TRUE
                            }
                        }
                    }
                    merged_membership<-membership$merges(merge1,merge2)
                }
                else
                {
                    merged_membership<-membership$merges()
                }
                digest_already_merged <<- c(digest_already_merged,list(d))
                return(merged_membership)
            }
        },
        precompute = function() {},
        model_penalty = function(model)
        {
            # BIC-like penalty of the connectivity parameters in the ICL
            # (without the 1/2 factor): n_parameters * log(number of observations).
            # model is the list of the model parameters exported by the C++ code
            model$n_parameters * .self$log_data_number()
        },
        plot_obs_pred = function(Q) {},
        plot_parameters = function(Q) {},
        show = function()
        {
            cat("blockmodels object\n")
            cat(paste("    model:",model_name,"\n"))
            cat(paste("    membership:",membership_name,"\n"))
            cat(paste("    network:",.self$show_network(),"\n"))
            if(length(ICL)>0)
            {
                cat(paste("    maximum of ICL:",memberships[[which.max(ICL)]]$show_short(),"\n"))
                cat("    Most usefull fields and methods:\n")
                cat("        The following fields are indexed by the number of groups:\n")
                cat("            $ICL : vector of ICL\n")
                cat("            $PL : vector of pseudo log liklihood\n")
                cat("            $memberships : list of memberships founds by estimation\n")
                cat("                           each membership is represented object\n")
                cat("            $model_parameters : models parameters founds by estimation\n")
                cat("        Estimation methods:\n")
                cat("            $estimate(reinitalization_effort=1) : to run again estimation with a\n")
                cat("                                                  higher reinitalization effort\n")
                cat("            $add_inits(partitions) : to run the estimation from given partitions\n")
                cat("                                     (list(rows, columns) for LBM), then explore again\n")
                cat("        Plotting methods:\n")
                cat("            $plot_obs_pred(Q) : to plot the obeserved and predicted network for Q groups\n")
                cat("            $plot_parameters(Q) : to plot the model_parameters for Q groups\n")
                cat("            Please note that each membership object have a plotting pethod\n")
            }
            else
            {
                cat("    Estimation not done.\n")
                cat("    Run $estimate(). You can specify a reinitialization effort, by default 1.\n")
            }

        }
    )
)

