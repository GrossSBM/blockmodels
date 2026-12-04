
our %config;

if($example==1)
{
    $config{'SBM_NPC'} = '30';
    $config{'SBM_Q'} = '3';
    $config{'LBM_NPC'} = 'c(50,40)';
    $config{'LBM_Q'} = 'c(2,3)';
    $config{'EXAMPLE_TEST_ARGS'}='';
}
else
{
    $config{'SBM_NPC'} = '10';
    $config{'SBM_Q'} = '2';
    $config{'LBM_NPC'} = 'c(20,10)';
    $config{'LBM_Q'} = 'c(1,2)';
    $config{'EXAMPLE_TEST_ARGS'} = ", plotting='', explore_min=2, explore_max=2, ncores=2, verbosity=0";
}


$config{'MEMBERSHIP_ARG'} = "membership_type";
$config{'MODEL_ARG'} = "verbosity=6,\n    autosave='',\n    plotting=character(0),\n    exploration_factor=1.5,\n    exploration_direction=numeric(0),\n    explore_min=4,\n    explore_max=Inf,\n    ncores=min(detectCores(), 8),\n    nodes_covariates=list()";
$config{'SCALAR_MODEL_ARG'} = "adj";
$config{'MULTIVARIATE_MODEL_ARG'} = "adj";

$config{'MEMBERSHIP_ARG_ITEM'} = 
    "\\item{membership_type}{The type of node membership, i.e. 'SBM', 'SBM_sym' or 'LBM'}";

$config{'MODEL_ARG_ITEM'} =
    "\\item{verbosity}{The verbosity level, 0 means quiet. Level 1 display the phase of reinitialization. Level 2 display the level 1 and the ascending and descending phase for the number of groups. Level 3 display the level 2 and the number current number of groups which is estimated. Level 4 display the level 3 and the steps inside the estimation. Level 5 display the level 4, the current status of parallel running jobs and the current sub-step. Level 6 display level 5 and informations about ICL criteria found. Default is level 6. This parameter can be changed by accessing to the field \$verbosity of the object.}\n".
    "\\item{autosave}{If \\var{autosave} != '', after each estimation, the model object is writed into file \\var{autosave}. The model object is readable by the function \\var{readRDS}. Use-it for long computation to allow restarting the estimation on system crash. You can use it to alanyze the partial results when the estimation is running. This parameter can be changed by accessing to the field \$autosave of the object.}\n".
    "\\item{plotting}{Control plot of ICL values while the estimation is running. If plotting==character(0) (the default), plots are done on screen, if plotting=='', no plot are done, if plotting is a filename, plots are done in this filename. This parameter can be changed by accessing the field \$plotting of the object.}".
    "\\item{exploration_factor}{Control the exploration of the number of groups. The exploration is stop when the number of groups reach exploration factor times the current maximum. By default 1.5. This parameter can be changed by accessing the field \$exploration_factor of the object.}\n".
    "\\item{explore_min}{Explore to the explore_min number of groups even if the exploration_factor rule is satisfied. By default 4. This parameter can be changed by accessing the field \$explore_min of the object.}\n".
    "\\item{explore_max}{Stop exploration after explore_max number of group in any case. By default Inf. This parameter can be changed by accessing the field \$explore_max of the object.}\n".
    "\\item{exploration_direction}{Only for LBM membership. Control the exploration direction for groups number. When provided, the exploring strategy is made to explore the provided group number. Must be a vector of two integer value representing the row group number and the column group number.}\n".
    "\\item{ncores}{Number of parallel jobs to launch different EM intializations. By default min(detectCores(), 8). This parameter can be changed by accessing the field \$ncores of the object. This parameters is used only on Linux. Parallism is disabled on other plateform. (Not working on Windows, not tested on Mac OS, not tested on *BSD.)}\n".
    "\\item{nodes_covariates}{A list containing the (optional) nodes covariates. For SBM or SBM_sym, the list must contain one element named 'node', a matrix with as many rows as the number of nodes. For the LBM membership type, the list may contain one or two elements, named 'row' or 'col', the elements must be matrices with the number of rows corresponding to the number of nodes for the corresponding type of nodes (row or col). The block proportions of each node are given by a multinomial logistic regression on its covariates: include a column of ones in the matrix to have an intercept. The covariates must not contain missing values.}";

$config{'SCALAR_MODEL_ARG_ITEM'} =
    "\\item{adj}{The adjacency matrix. It may contain missing values (\\code{NA}): the corresponding dyads are not observed, and are ignored in the likelihood, the estimation of the parameters and the ICL. This assumes that the dyads are missing at random; see the package missSBM for other sampling designs. The diagonal is ignored for SBM and SBM_sym memberships.}";

$config{'MULTIVARIATE_MODEL_ARG_ITEM'} = 
    "\\item{adj}{The list of adjacency matrices. All matrices must have the same size. Missing values (\\code{NA}) are not supported for multivariate models.}";

$config{'MULTIVARIATE_MODEL_NA_ARG_ITEM'} = 
    "\\item{adj}{The list of adjacency matrices. All matrices must have the same size. They may contain missing values (\\code{NA}): the missing entries are ignored in the likelihood, the estimation of the parameters and the ICL. As the layers are independent given the blocks, a dyad missing on some layers only still contributes through its observed layers. This assumes that the entries are missing at random. The diagonal is ignored for SBM and SBM_sym memberships.}";

$config{'MULTIVARIATE_MODEL_NA_DEP_ARG_ITEM'} = 
    "\\item{adj}{The list of adjacency matrices. All matrices must have the same size. They may contain missing values (\\code{NA}): a dyad contributes through the marginal law of the layers observed on it (the layers are dependent given the blocks), and a dyad observed on no layer is ignored; the number of observations in the ICL is the number of dyads observed on at least one layer. This assumes that the entries are missing at random. The dependence between two layers is only informed by the dyads where both are observed: a warning is issued when two layers are never observed together. The diagonal is ignored for SBM and SBM_sym memberships.}";

$config{'METHODS_SECTION'} =
    "\\describe{\n".
    "\\item{\\code{\$estimate(reinitialization_effort = 1)}}{Estimation: exploration of the numbers of groups (splits and merges of the groups). Can be run again with a higher reinitialization effort.}\n".
    "\\item{\\code{\$add_inits(partitions, reinitialization_effort = 1, explore = TRUE)}}{Estimation from given partitions of the nodes: a vector of labels, or a list of them; for LBM, a list (rows, columns) of two vectors, or a list of such lists. The fit from a partition with Q groups (Q1 + Q2 for LBM) replaces the current one if its ICL is higher; the numbers of groups up to Q are explored first if needed. With \\code{explore = TRUE}, the exploration is then run again from the new fits.}\n".
    "}";

$config{'COVARIATES_ARG'} = 'covariates';

$config{'COVARIATES_ARG_ITEM'} =
    "\\item{covariates}{Covariates matrix, or list of covariates matrices. Covariates matrix must have the same size than the adjacency matrix, and must not contain missing values.}";
