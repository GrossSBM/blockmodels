
/*
 * This is package skeleton for gaussian model
 *
 * You should delete this header when the gaussian model is ready for use to avoid
 * any confusion
 */

class gaussian
{
    public:

    class network : public scalar_network
    {
        public:
        // precomputed values for the likelihood
        double accu_adj_square;
        double accu_adjZD_square;

        network(Rcpp::List & network_from_R) : scalar_network(static_cast<SEXP>(network_from_R["adjacency"]))
        {
            accu_adj_square = accu( adj % adj );
            accu_adjZD_square = accu_adj_square - accu( adj_diag % adj_diag );
        }
    };

    // parameters
    unsigned int n_parameters;
    mat mu;
    double sigma2;

    scalar_products prod;

    /* Here you must put the gaussian model parameters */

    gaussian(SBM & membership, gaussian::network & net)
    {
        /* Here you must intialize the number of parameters (n_parameters) and
         * your model parameters, knowing the membership and the network in the
         * SBM case
         */
        n_parameters = membership.Z.n_cols * membership.Z.n_cols+1;
        mu.set_size(membership.Z.n_cols,membership.Z.n_cols);
    }
    
    gaussian(SBM_sym & membership, gaussian::network & net)
    {
        /* Here you must intialize the number of parameters (n_parameters) and
         * your model parameters, knowing the membership and the network in the
         * SBM_sym case
         */
        n_parameters = membership.Z.n_cols * (membership.Z.n_cols+1)/2+1;
        mu.set_size(membership.Z.n_cols,membership.Z.n_cols);
    }
    
    gaussian(LBM & membership, gaussian::network & net)
    {
        /* Here you must intialize the number of parameters (n_parameters) and
         * your model parameters, knowing the membership and the network in the
         * LBM case 
         */
        n_parameters = membership.Z1.n_cols * membership.Z2.n_cols+1;
        mu.set_size(membership.Z1.n_cols,membership.Z2.n_cols);
    }

    inline
    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["n_parameters"] = n_parameters;
        values["mu"] = mu;
        values["sigma2"] = sigma2;

        /* Here you must define the export way of your model parameters in the
         * list values. This is this list which is returned to R. */

        return values;
    }

    /* Keep this. When this is not usefull, this is not used. */
    inline vec to_vector();
    gaussian(SBM &, const vec &);
    gaussian(SBM_sym &, const vec &);
    gaussian(LBM &, const vec &);
};





/* Function for the model.
 */

/******************************************************************************
 *
 * Notations :
 *
 * i a row node
 * j a col node
 * q a row class
 * l a col class
 *
 * (for SBM there are no distinctions between row and col nodes and classes)
 *
 * f(i,j,q,l) the prob or density of the variable
 * X_{ij} conditionnally to i belong to class q and j to class l
 *
 * logf(i,j,q,l) is a quicker way to write log(f(i,j,q,l))
 *
 ******************************************************************************/





/* Usefull, Optional
 *
 * If you have direct formula to compute the following form, use it, else skip
 * this definition and delete this definition.
 *
 * forall i,q ; lZ_{iq} += \sum_{jl} Z_{jl} (logf(i,j,q,l) + logf(j,i,l,q)
 *
 * This is usefull for SBM. See bernoulli and poisson for example.
 */

template<>
inline
void e_fixed_step(SBM & membership,
                  gaussian & model,
                  gaussian::network & net,
                  mat & lZ)
{
    model.prod.update_sbm(net, membership.Z);
    const scalar_products & p = model.prod;
    lZ += 1.0/(2*model.sigma2) * (
            - p.MZ * (model.mu.t() % model.mu.t())
            + 2 * p.AZ * model.mu.t()
            - p.MtZ * (model.mu % model.mu)
            + 2 * p.AtZ * model.mu
        );
}





/* Usefull, Optional
 *
 * If you have direct formula to compute the following form, use it, else skip
 * this definition and delete this definition.
 *
 * forall i,q ; lZ_{iq} += \sum_{jl} Z_{jl} logf(i,j,q,l)
 *
 * This is usefull for SBM_sym. See bernoulli and poisson for example.
 */

template<>
inline
void e_fixed_step(SBM_sym & membership,
                  gaussian & model,
                  gaussian::network & net,
                  mat & lZ)
{
    model.prod.update_sym(net, membership.Z);
    const scalar_products & p = model.prod;
    lZ  += 1.0/(2*model.sigma2) * (
            - p.MZ * (model.mu % model.mu)
            + 2 * p.AZ * model.mu
        );
}





/* Usefull, Optional
 *
 * If you have direct formula to compute the following form, use it, else skip
 * this definition and delete this definition.
 *
 * forall i,q ; lZ1_{iq} += \sum_{jl} Z2_{jl} logf(i,j,q,l)
 * forall j,l ; lZ2_{jl} += \sum_{iq} Z1_{iq} logf(i,j,q,l)
 *
 * This is usefull for LBM. See bernoulli and poisson for example.
 */

template<>
inline
void e_fixed_step(LBM & membership,
                  gaussian & model,
                  gaussian::network & net,
                  mat & lZ1,
                  mat & lZ2)
{
    model.prod.update_lbm(net, membership.Z1, membership.Z2);
    const scalar_products & p = model.prod;
    lZ1 += 1.0/(2*model.sigma2) * (
            - p.MZ * (model.mu.t() % model.mu.t())
            + 2 * p.AZ * model.mu.t()
        );
    lZ2 += 1.0/(2*model.sigma2) * (
            - p.MtZ * (model.mu % model.mu)
            + 2 * p.AtZ * model.mu
        );
}





/* Usefull, Optional
 *
 * If you have a explicit formula to compute the maximum of PL in respect to
 * model parameters, knowing the membership, use it, else skip and delete this
 * definition. In the case of SBM.
 *
 * This function must return PL in the maximum.
 * 
 * This is usefull for SBM. See bernoulli and poisson for example.
 */

// M step shared by SBM, SBM_sym and LBM
inline
double gaussian_m_step(const mat & Zr, gaussian & model, double nb_obs, double accu_adj_square)
{
    mat ZtAZ = Zr.t() * model.prod.AZ;
    mat ZtOZ = Zr.t() * model.prod.MZ;
    model.mu = ZtAZ / ZtOZ;
    double all_accu_except_square_adj = accu(
            (
                (model.mu % model.mu)
                %
                ZtOZ
            )
            -
            (
                2 * model.mu
                %
                ZtAZ
            )
        );
    model.sigma2 = 1.0/nb_obs * (
            accu_adj_square + all_accu_except_square_adj
        );
    return
        (
            -.5*nb_obs*log(2*M_PI*model.sigma2)
            -1.0/(2*model.sigma2)*(accu_adj_square + all_accu_except_square_adj)
        );
}

template<>
inline
double m_step(SBM & membership,
              gaussian & model,
              gaussian::network & net)
{
    model.prod.update_sbm(net, membership.Z);
    return gaussian_m_step(membership.Z, model, net.nb_obsZD, net.accu_adjZD_square);
}





/* Usefull, Optional
 *
 * If you have a explicit formula to compute the maximum of PL in respect to
 * model parameters, knowing the membership, use it, else skip and delete this
 * definition. In the case of SBM_sym.
 *
 * This function must return PL in the maximum.
 * 
 * This is usefull for SBM_sym. See bernoulli and poisson for example.
 */

template<>
inline
double m_step(SBM_sym & membership,
              gaussian & model,
              gaussian::network & net)
{
    model.prod.update_sym(net, membership.Z);
    return gaussian_m_step(membership.Z, model, net.nb_obsZD, net.accu_adjZD_square)/2;
}





/* Usefull, Optional
 *
 * If you have a explicit formula to compute the maximum of PL in respect to
 * model parameters, knowing the membership, use it, else skip and delete this
 * definition. In the case of LBM.
 *
 * This function must return PL in the maximum.
 * 
 * This is usefull for LBM. See bernoulli and poisson for example.
 */

template<>
inline
double m_step(LBM & membership,
              gaussian & model,
              gaussian::network & net)
{
    model.prod.update_lbm(net, membership.Z1, membership.Z2);
    return gaussian_m_step(membership.Z1, model, net.nb_obs, net.accu_adj_square);
}





/* If you have defined m_step(SBM &, gaussian &, gaussian::network &)
 * Then
 *     Useless
 * Else
 *     Usefull, Optional
 *
 * If you have direct formula to compute PL, without loops over (i,j,q,l), in
 * the case of SBM, use it.
 *
 * See poisson_covariate for example.
 */

// template<>
// inline
// double PL(gaussian & model,
//           SBM & membership,
//           gaussian::network & net)





/* If you have defined m_step(SBM_sym &, gaussian &, gaussian::network &)
 * Then
 *     Useless
 * Else
 *     Usefull, Optional
 *
 * If you have direct formula to compute PL, without loops over (i,j,q,l), in
 * the case of SBM_sym, use it.
 *
 * See poisson_covariate for example.
 */

// template<>
// inline
// double PL(gaussian & model,
//           SBM_sym & membership,
//           gaussian::network & net)





/* If you have defined m_step(LBM &, gaussian &, gaussian::network &)
 * Then
 *     Useless
 * Else
 *     Usefull, Optional
 *
 * If you have direct formula to compute PL, without loops over (i,j,q,l), in
 * the case of LBM, use it.
 *
 * See poisson_covariate for example.
 */

// template<>
// inline
// double PL(gaussian & model,
//           LBM & membership,
//           gaussian::network & net)





/* If one of the following specialization
 *     - m_step(LBM &, gaussian &, gaussian::network)
 *     - m_step(SBM &, gaussian &, gaussian::network)
 *     - m_step(SBM_sym &, gaussian &, gaussian::network)
 *   is not defined
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * Export the model parameters as a vector.
 *
 * See naive_bernoulli and poisson_covariates for example.
 */

// inline
// vec gaussian::to_vector()
// {
// }





/* If m_step(SBM &, gaussian &, gaussian::network) is not defined
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 * 
 * Constructor of the model, from a vector of parameter named vectorized with
 * the given membership of type SBM.
 *
 * See naive_bernoulli for example.
 */

// gaussian::gaussian(SBM & membership, const vec & vectorized)
// {
// }





/* If m_step(SBM_sym &, gaussian &, gaussian::network) is not defined
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 * 
 * Constructor of the model, from a vector of parameter named vectorized with
 * the given membership of type SBM_sym.
 *
 * See naive_bernoulli for example.
 */

// gaussian::gaussian(SBM_sym & membership, const vec & vectorized)
// {
// }





/* If m_step(LBM &, gaussian &, gaussian::network) is not defined
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 * 
 * Constructor of the model, from a vector of parameter named vectorized with
 * the given membership of type LBM.
 *
 * See naive_bernoulli for example.
 */

// gaussian::gaussian(LBM & membership, const vec & vectorized)
// {
// }





/* If one of the following specialization
 *     - m_step(LBM &, gaussian &, gaussian::network)
 *     - m_step(SBM &, gaussian &, gaussian::network)
 *     - m_step(SBM_sym &, gaussian &, gaussian::network)
 *   is not defined
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * From the given model, in the given direction for model parameters, return the
 * maximum betwenn 1 and the maximum step the descend algorithm can do.
 *
 * See naive_bernoulli for example.
 *
 * If you don't have any constraint on you parameter vector, return 1, else, use
 * your brain.
 */





/* If you have defined m_step(SBM &, gaussian &, gaussian::network &)
 * Then
 *     Useless
 * Else
 *     Usefull, Optional
 *
 * If you have a direct formula to compute the gradient of PL in respect to your
 * parameters vectors without loops over (i,j,q,l), in the case of SBM, use it.
 *
 * See poisson_covariates for example.
 */

// template<>
// inline
// vec grad(gaussian & model,
//          SBM & membership,
//          gaussian::network & net)
// {
// }





/* If you have defined m_step(SBM_sym &, gaussian &, gaussian::network &)
 * Then
 *     Useless
 * Else
 *     Usefull, Optional
 *
 * If you have a direct formula to compute the gradient of PL in respect to your
 * parameters vectors without loops over (i,j,q,l), in the case of SBM, use it.
 *
 * See poisson_covariates for example.
 */

// template<>
// inline
// vec grad(gaussian & model,
//          SBM_sym & membership,
//          gaussian::network & net)
// {
// }





/* If you have defined m_step(LBM &, gaussian &, gaussian::network &)
 * Then
 *     Useless
 * Else
 *     Usefull, Optional
 *
 * If you have a direct formula to compute the gradient of PL in respect to your
 * parameters vectors without loops over (i,j,q,l), in the case of LBM, use it.
 *
 * See poisson_covariates for example.
 */

// template<>
// inline
// vec grad(gaussian & model,
//          LBM & membership,
//          gaussian::network & net)
// {
// }





/* If one of the following specialization
 *     - grad(gaussian &, LBM &, gaussian::network)
 *     - grad(gaussian &, SBM &, gaussian::network)
 *     - grad(gaussian &, SBM_sym &, gaussian::network)
 *   is Usefull and not defined
 * Then
 *     Usefull, Optional
 * Else
 *     Useless
 *
 * The gradient of logf(i,j,q,l) in respect to the parameter vector.
 */

// template<>
// inline
// vec grad_logf(gaussian & model,
//               gaussian::network & net,
//               unsigned int i,
//               unsigned int j,
//               unsigned int q,
//               unsigned int l)
// {
// }





/* If grad_logf(gaussian &,
 *         gaussian::network &,
 *         unsigned int,
 *         unsigned int,
 *         unsigned int,
 *         unsigned int)
 *    is Usefull and not defined
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 *
 * The derivative of logf(i,j,q,l) in respect to the k-th parameters of the
 * parameter vector.
 *
 * See naive_bernoulli for example.
 */

// inline
// double grad_logf(gaussian & model,
//                  gaussian::network & net,
//                  unsigned int i,
//                  unsigned int j,
//                  unsigned int q,
//                  unsigned int l,
//                  unsigned int k)
// {
// }





/* If one of the following specialization
 *     - PL(gaussian &, SBM &, gaussian::network)
 *     - PL(gaussian &, SBM_sym &, gaussian::network)
 *     - PL(gaussian &, LBM &, gaussian::network)
 *   is Usefull and not definied
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * logf(i,j,q,l) see notations.
 */

// inline
// double logf(gaussian & model,
//             gaussian::network & net,
//             unsigned int i,
//             unsigned int j,
//             unsigned int q,
//             unsigned int l)
// {
// }
