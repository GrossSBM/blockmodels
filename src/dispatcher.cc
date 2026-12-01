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
