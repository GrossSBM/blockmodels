
#include "conf.h"

#include <RcppArmadillo.h>
#include <string>

using namespace arma;

#include "misc_functions.h"
#include "nodes_covariates.h"
#include "scalar_network.h"
#include "memberships/sbm.h"
#include "memberships/lbm.h"
#include "generic_functions.h"
#include "model_base.h"
#include "general_em.h"
#include "models/naive_bernoulli.h"
#include "models/bernoulli.h"
#include "models/poisson.h"
#include "models/poisson_covariates.h"
#include "models/gaussian.h"
#include "models/gaussian_multivariate.h"
#include "models/gaussian_multivariate_independent.h"
#include "models/gaussian_multivariate_independent_homoscedastic.h"
#include "models/bernoulli_covariates.h"
#include "models/bernoulli_covariates_fast.h"
#include "models/bernoulli_multiplex.h"
#include "models/gaussian_covariates.h"


// Each model must have an entry here
#define BM_MODELS(X) \
    X(naive_bernoulli) \
    X(bernoulli) \
    X(bernoulli_covariates) \
    X(bernoulli_covariates_fast) \
    X(bernoulli_multiplex) \
    X(poisson) \
    X(poisson_covariates) \
    X(gaussian) \
    X(gaussian_multivariate) \
    X(gaussian_multivariate_independent) \
    X(gaussian_multivariate_independent_homoscedastic) \
    X(gaussian_covariates)

// network built once on the R side, shared by the EM runs (and the forked workers)
struct network_holder_base
{
    std::string model_name;
    virtual ~network_holder_base() {}
};

template<class network_type>
struct network_holder : public network_holder_base
{
    network_type net;
    network_holder(const std::string & name, Rcpp::List & network_from_R) : net(network_from_R)
    {
        model_name = name;
    }
};

template<class membership_type, class model_type, class network_type, bool real_EM>
Rcpp::List estim(membership_type & membership_init,
                 const std::string & model_name,
                 SEXP network_from_R)
{
    if(TYPEOF(network_from_R) == EXTPTRSXP)
    {
        Rcpp::XPtr<network_holder_base> holder(network_from_R);
        network_holder<network_type> * typed = dynamic_cast<network_holder<network_type> *>(holder.get());
        if(typed == NULL || holder->model_name != model_name)
            Rcpp::stop("The network was built for another model.");
        result<membership_type, model_type> res =
            em<membership_type, model_type, network_type, real_EM>( membership_init, typed->net );
        return res.export_to_R();
    }

    Rcpp::List network_list(network_from_R);
    network_type net(network_list);

    result<membership_type, model_type> res =
        em<membership_type, model_type, network_type, real_EM>( membership_init, net );

    return res.export_to_R();
}

template<class membership_type, bool real_EM>
Rcpp::List dispatcher_model(membership_type & membership_init,
                      std::string & model_name,
                      SEXP network_from_R)
{
    #define BM_DISPATCH_MODEL(m) \
    if(model_name == #m) \
        return estim<membership_type, m, m::network, real_EM>(membership_init, model_name, network_from_R);
    BM_MODELS(BM_DISPATCH_MODEL)
    #undef BM_DISPATCH_MODEL

    Rcpp::stop("Unknown model: " + model_name);
}

template<class membership_type, bool real_EM>
Rcpp::List init_membership_and_dispatcher_model(Rcpp::List & membership_from_R,
                                          std::string & model_name,
                                          SEXP network_from_R)
{
    membership_type membership_init(membership_from_R);
    return dispatcher_model<membership_type,real_EM>(
            membership_init, model_name, network_from_R);
}

template<bool real_EM>
Rcpp::List distpatcher_membership_model(std::string & membership_name,
                                  Rcpp::List & membership_init_from_R,
                                  std::string & model_name,
                                  SEXP network_from_R)
{
    /* Each membership must have a entry here */

    if(membership_name == "SBM")
        return init_membership_and_dispatcher_model<SBM,real_EM>(membership_init_from_R,
                                                                 model_name,
                                                                 network_from_R);
    
    if(membership_name == "SBM_sym")
        return init_membership_and_dispatcher_model<SBM_sym,real_EM>(membership_init_from_R,
                                                                 model_name,
                                                                 network_from_R);
    
    if(membership_name == "LBM")
        return init_membership_and_dispatcher_model<LBM,real_EM>(membership_init_from_R,
                                                                 model_name,
                                                                 network_from_R);

    Rcpp::stop("Unknown membership: " + membership_name);
}

RcppExport
SEXP dispatcher(SEXP membership_name,
                SEXP membership_init_from_R,
                SEXP model_name,
                SEXP network_from_R,
                SEXP real_EM);

RcppExport
SEXP make_network(SEXP model_name, SEXP network_from_R);
