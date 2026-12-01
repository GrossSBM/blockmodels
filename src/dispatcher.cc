#include "dispatcher.h"

SEXP dispatcher(SEXP sexp_membership_name,
                SEXP sexp_membership_init_from_R,
                SEXP sexp_model_name,
                SEXP sexp_network_from_R,
                SEXP sexp_real_EM)
{
    BEGIN_RCPP

    std::string membership_name = Rcpp::as<std::string>(sexp_membership_name);
    Rcpp::List membership_init_from_R(sexp_membership_init_from_R);
    std::string model_name = Rcpp::as<std::string>(sexp_model_name);
    SEXP network_from_R = sexp_network_from_R;
    bool real_EM = Rcpp::as<bool>(sexp_real_EM);

    if(real_EM)
        return distpatcher_membership_model<true>(membership_name,
                                                  membership_init_from_R,
                                                  model_name,
                                                  network_from_R);
    else
        return distpatcher_membership_model<false>(membership_name,
                                                  membership_init_from_R,
                                                  model_name,
                                                  network_from_R);

    END_RCPP
}

SEXP make_network(SEXP sexp_model_name, SEXP sexp_network_from_R)
{
    BEGIN_RCPP

    std::string model_name = Rcpp::as<std::string>(sexp_model_name);
    Rcpp::List network_from_R(sexp_network_from_R);

    #define BM_MAKE_NETWORK(m) \
    if(model_name == #m) \
        return Rcpp::XPtr<network_holder_base>(new network_holder<m::network>(model_name, network_from_R), true);
    BM_MODELS(BM_MAKE_NETWORK)
    #undef BM_MAKE_NETWORK

    Rcpp::stop("Unknown model: " + model_name);

    END_RCPP
}

SEXP gradient_check(SEXP sexp_membership_name, SEXP sexp_model_name, SEXP sexp_membership_init,
                    SEXP sexp_network, SEXP sexp_h)
{
    BEGIN_RCPP

    std::string membership_name = Rcpp::as<std::string>(sexp_membership_name);
    std::string model_name = Rcpp::as<std::string>(sexp_model_name);
    Rcpp::List membership_init(sexp_membership_init);
    Rcpp::List network(sexp_network);
    double h = Rcpp::as<double>(sexp_h);

    #define BM_CHECK_GRADIENT(m) \
    if(model_name == #m) \
    { \
        if(membership_name == "SBM") return check_gradient<SBM, m>(membership_init, network, h); \
        if(membership_name == "SBM_sym") return check_gradient<SBM_sym, m>(membership_init, network, h); \
        if(membership_name == "LBM") return check_gradient<LBM, m>(membership_init, network, h); \
    }
    BM_BFGS_MODELS(BM_CHECK_GRADIENT)
    #undef BM_CHECK_GRADIENT

    Rcpp::stop("No numerical M step for this model and membership.");

    END_RCPP
}

