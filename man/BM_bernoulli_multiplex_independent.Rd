\name{BM_bernoulli_multiplex_independent}
\alias{BM_bernoulli_multiplex_independent}
\alias{\S4method{BM_bernoulli_multiplex_independent}{new}}
\title{Perform estimation on blockmodels for multiplex binary networks with
    independent layers}
\description{
    With the provided network and blockmodel type, estimate number of groups,
parameters and node membership. The network has several binary layers on the
same nodes. Given the blocks of the nodes, the layers are independent, each
one following a Bernoulli blockmodel with its own connectivity matrix: there is
no interaction between the layers (see \code{\link{BM_bernoulli_multiplex}} for
a model of the dependence between the layers). The estimated connectivity
matrices are stored in \code{model_parameters[[Q]]$pi}, a list with one matrix
per layer.}
\usage{\S4method{BM_bernoulli_multiplex_independent}{new}(
    membership_type, 
    adj, 
    verbosity=6,
    autosave='',
    plotting=character(0),
    exploration_factor=1.5,
    exploration_direction=numeric(0),
    explore_min=4,
    explore_max=Inf,
    ncores=min(detectCores(), 8),
    nodes_covariates=list())}
\arguments{
    \item{membership_type}{The type of node membership, i.e. 'SBM', 'SBM_sym' or 'LBM'}
    \item{adj}{The list of adjacency matrices. All matrices must have the same size. They may contain missing values (\code{NA}): the missing entries are ignored in the likelihood, the estimation of the parameters and the ICL. As the layers are independent given the blocks, a dyad missing on some layers only still contributes through its observed layers. This assumes that the entries are missing at random. The diagonal is ignored for SBM and SBM_sym memberships.}
    \item{verbosity}{The verbosity level, 0 means quiet. Level 1 display the phase of reinitialization. Level 2 display the level 1 and the ascending and descending phase for the number of groups. Level 3 display the level 2 and the number current number of groups which is estimated. Level 4 display the level 3 and the steps inside the estimation. Level 5 display the level 4, the current status of parallel running jobs and the current sub-step. Level 6 display level 5 and informations about ICL criteria found. Default is level 6. This parameter can be changed by accessing to the field $verbosity of the object.}
\item{autosave}{If \var{autosave} != '', after each estimation, the model object is writed into file \var{autosave}. The model object is readable by the function \var{readRDS}. Use-it for long computation to allow restarting the estimation on system crash. You can use it to alanyze the partial results when the estimation is running. This parameter can be changed by accessing to the field $autosave of the object.}
\item{plotting}{Control plot of ICL values while the estimation is running. If plotting==character(0) (the default), plots are done on screen, if plotting=='', no plot are done, if plotting is a filename, plots are done in this filename. This parameter can be changed by accessing the field $plotting of the object.}\item{exploration_factor}{Control the exploration of the number of groups. The exploration is stop when the number of groups reach exploration factor times the current maximum. By default 1.5. This parameter can be changed by accessing the field $exploration_factor of the object.}
\item{explore_min}{Explore to the explore_min number of groups even if the exploration_factor rule is satisfied. By default 4. This parameter can be changed by accessing the field $explore_min of the object.}
\item{explore_max}{Stop exploration after explore_max number of group in any case. By default Inf. This parameter can be changed by accessing the field $explore_max of the object.}
\item{exploration_direction}{Only for LBM membership. Control the exploration direction for groups number. When provided, the exploring strategy is made to explore the provided group number. Must be a vector of two integer value representing the row group number and the column group number.}
\item{ncores}{Number of parallel jobs to launch different EM intializations. By default min(detectCores(), 8). This parameter can be changed by accessing the field $ncores of the object. This parameters is used only on Linux. Parallism is disabled on other plateform. (Not working on Windows, not tested on Mac OS, not tested on *BSD.)}
\item{nodes_covariates}{A list containing the (optional) nodes covariates. For SBM or SBM_sym, the list must contain one element named 'node', a matrix with as many rows as the number of nodes. For the LBM membership type, the list may contain one or two elements, named 'row' or 'col', the elements must be matrices with the number of rows corresponding to the number of nodes for the corresponding type of nodes (row or col). The block proportions of each node are given by a multinomial logistic regression on its covariates: include a column of ones in the matrix to have an intercept. The covariates must not contain missing values.}
}
\section{Methods}{\describe{
\item{\code{$estimate(reinitialization_effort = 1)}}{Estimation: exploration of the numbers of groups (splits and merges of the groups). Can be run again with a higher reinitialization effort.}
\item{\code{$add_inits(partitions, reinitialization_effort = 1, explore = TRUE)}}{Estimation from given partitions of the nodes: a vector of labels, or a list of them; for LBM, a list (rows, columns) of two vectors, or a list of such lists. The fit from a partition with Q groups (Q1 + Q2 for LBM) replaces the current one if its ICL is higher; the numbers of groups up to Q are explored first if needed. With \code{explore = TRUE}, the exploration is then run again from the new fits.}
}}
\examples{\dontrun{

##
## SBM
##

## generation of one SBM network
npc <- 30 # nodes per class
Q <- 3 # classes
n <- npc * Q # nodes
Z<-diag(Q)\%x\%matrix(1,npc,1)
P1<-matrix(runif(Q*Q),Q,Q) # connectivity matrix of the first layer
P2<-matrix(runif(Q*Q),Q,Q) # connectivity matrix of the second layer
M1<-1*(matrix(runif(n*n),n,n)<Z\%*\%P1\%*\%t(Z)) ## adjacency matrices
M2<-1*(matrix(runif(n*n),n,n)<Z\%*\%P2\%*\%t(Z))

## estimation
my_model <- BM_bernoulli_multiplex_independent("SBM",list(M1,M2) )
my_model$estimate()
which.max(my_model$ICL)

##
## SBM symmetric
##

## generation of one SBM_sym network
npc <- 30 # nodes per class
Q <- 3 # classes
n <- npc * Q # nodes
Z<-diag(Q)\%x\%matrix(1,npc,1)
P1<-matrix(runif(Q*Q),Q,Q)
P2<-matrix(runif(Q*Q),Q,Q)
P1[lower.tri(P1)]<-t(P1)[lower.tri(P1)]
P2[lower.tri(P2)]<-t(P2)[lower.tri(P2)]
M1<-1*(matrix(runif(n*n),n,n)<Z\%*\%P1\%*\%t(Z)) ## adjacency matrices
M2<-1*(matrix(runif(n*n),n,n)<Z\%*\%P2\%*\%t(Z))
M1[lower.tri(M1)]<-t(M1)[lower.tri(M1)]
M2[lower.tri(M2)]<-t(M2)[lower.tri(M2)]

## estimation
my_model <- BM_bernoulli_multiplex_independent("SBM_sym",list(M1,M2) )
my_model$estimate()
which.max(my_model$ICL)

##
## LBM
##

## generation of one LBM network
npc <- c(50,40) # nodes per class
Q <- c(2,3) # classes
n <- npc * Q # nodes
Z1<-diag(Q[1])\%x\%matrix(1,npc[1],1)
Z2<-diag(Q[2])\%x\%matrix(1,npc[2],1)
P1<-matrix(runif(Q[1]*Q[2]),Q[1],Q[2])
P2<-matrix(runif(Q[1]*Q[2]),Q[1],Q[2])
M1<-1*(matrix(runif(n[1]*n[2]),n[1],n[2])<Z1\%*\%P1\%*\%t(Z2)) ## adjacency matrices
M2<-1*(matrix(runif(n[1]*n[2]),n[1],n[2])<Z1\%*\%P2\%*\%t(Z2))

## estimation
my_model <- BM_bernoulli_multiplex_independent("LBM",list(M1,M2) )
my_model$estimate()
which.max(my_model$ICL)
}}
