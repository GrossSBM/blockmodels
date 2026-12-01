
/*
 * This is package skeleton for poisson_covariates model
 *
 * You should delete this header when the poisson_covariates model is ready for use to avoid
 * any confusion
 */

class poisson_covariates : public bfgs_model
{
    public:

    class network : public covariates_network
    {
        public:
        network(Rcpp::List & network_from_R) : covariates_network(network_from_R, true) {}
    };

    // parameters
    unsigned int n_parameters;
    bool symmetric;

    /* Here you must put the poisson_covariates model parameters */
    mat lambda;
    colvec beta;

    poisson_covariates(SBM & membership, poisson_covariates::network & net)
    {
        const mat & Z = membership.Z;
        lambda = (Z.t() * net.AZ(Z, true, false)) / net.ZtMZ(Z, Z, true);

        beta.set_size(net.covariates.n_slices);
        beta.fill(0);

        n_parameters = lambda.n_elem + beta.n_elem;
        symmetric = false;
    }
    
    poisson_covariates(SBM_sym & membership, poisson_covariates::network & net)
    {
        const mat & Z = membership.Z;
        lambda = (Z.t() * net.AZ(Z, true, false)) / net.ZtMZ(Z, Z, true);

        beta.set_size(net.covariates.n_slices);
        beta.fill(0);

        n_parameters = lambda.n_rows*(lambda.n_rows+1)/2 + beta.n_elem;
        symmetric = true;
    }
    
    poisson_covariates(LBM & membership, poisson_covariates::network & net)
    {
        lambda = (membership.Z1.t() * net.AZ(membership.Z2, false, false)) / net.ZtMZ(membership.Z1, membership.Z2, false);

        beta.set_size(net.covariates.n_slices);
        beta.fill(0);

        n_parameters = lambda.n_rows * lambda.n_cols + net.covariates.n_slices;
        symmetric = false;
    }

    inline
    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["n_parameters"] = n_parameters;
        values["lambda"] = lambda;
        values["beta"] = beta;

        return values;
    }

    /* Keep this. When this is not usefull, this is not used. */
    inline vec to_vector();
    poisson_covariates(SBM &, const vec &);
    poisson_covariates(SBM_sym &, const vec &);
    poisson_covariates(LBM &, const vec &);
};




/* If one of the following specialization
 *     - m_step(LBM &, poisson_covariates &, poisson_covariates::network)
 *     - m_step(SBM &, poisson_covariates &, poisson_covariates::network)
 *   is not defined
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * Export the model parameters as a vector.
 *
 * See naive_bernoulli for example.
 */

inline
vec poisson_covariates::to_vector()
{
    vec out(n_parameters);
    vec vlambda = (symmetric) ? vech(lambda) : reshape(lambda,lambda.n_elem,1);

    out.subvec(0,vlambda.n_elem-1) = vlambda;
    out.subvec(vlambda.n_elem,n_parameters-1) = beta;
    return(out);
}




/* If m_step(SBM &, poisson_covariates &, poisson_covariates::network) is not defined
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

poisson_covariates::poisson_covariates(SBM & membership, const vec & vectorized)
{
    unsigned int Q=membership.Z.n_cols;
    lambda = reshape(vectorized.subvec(0,Q*Q-1),Q,Q);
    beta = vectorized.subvec(Q*Q,vectorized.n_elem-1);

    n_parameters = vectorized.n_elem;
    symmetric = false;
}




poisson_covariates::poisson_covariates(SBM_sym & membership, const vec & vectorized)
{
    unsigned int Q=membership.Z.n_cols;
    lambda = unvech(vectorized.subvec(0,Q*(Q+1)/2-1));
    beta = vectorized.subvec(Q*(Q+1)/2,vectorized.n_elem-1);

    n_parameters = vectorized.n_elem;
    symmetric = true;
}

/* If m_step(LBM &, poisson_covariates &, poisson_covariates::network) is not defined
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

poisson_covariates::poisson_covariates(LBM & membership, const vec & vectorized)
{
    unsigned int Q1=membership.Z1.n_cols;
    unsigned int Q2=membership.Z2.n_cols;
    lambda = reshape(vectorized.subvec(0,Q1*Q2-1),Q1,Q2);
    beta = vectorized.subvec(Q1*Q2,vectorized.n_elem-1);

    n_parameters = vectorized.n_elem;
    symmetric=false;
}




/* If one of the following specialization
 *     - m_step(LBM &, poisson_covariates &, poisson_covariates::network)
 *     - m_step(SBM &, poisson_covariates &, poisson_covariates::network)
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

template<class membership_type>
inline
double maximum_step_in_direction(membership_type & membership, poisson_covariates & model, poisson_covariates::network & net, vec & direction)
{
    vec vlambda = (model.symmetric) ? 
                        vech(model.lambda)
                        :
                        reshape(model.lambda,model.lambda.n_elem,1);
    double amax=1;
    for(unsigned int i=0;i<vlambda.n_elem;i++)
    {
        if(direction(i)!=0 && vlambda(i)*direction(i)<0)
        {
            double a=-vlambda(i)/direction(i);
            if(a<amax)
                amax=a;
        }
    }
    // no constraints on part of vector concering beta

    return(amax);
}




/* If one of the following specialization
 *     - grad(poisson_covariates &, LBM &, poisson_covariates::network)
 *     - grad(poisson_covariates &, SBM &, poisson_covariates::network)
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
// vec grad_logf(poisson_covariates & model,
//               poisson_covariates::network & net,
//               unsigned int i,
//               unsigned int j,
//               unsigned int q,
//               unsigned int l)
// {
// }




/* If grad(poisson_covariates &,
 *         poisson_covariates::network &,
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
// double grad_logf(poisson_covariates & model,
//                  poisson_covariates::network & net,
//                  unsigned int i,
//                  unsigned int j,
//                  unsigned int q,
//                  unsigned int l,
//                  unsigned int k)
// {
// }




/* If one of the following specialization
 *     - PL(poisson_covariates &, SBM &, poisson_covariates::network)
 *     - PL(poisson_covariates &, LBM &, poisson_covariates::network)
 *   is Usefull and not definied
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * logf(i,j,q,l) see notations.
 */

// inline
// double logf(poisson_covariates & model,
//             poisson_covariates::network & net,
//             unsigned int i,
//             unsigned int j,
//             unsigned int q,
//             unsigned int l)
// {
// }



// E = exp(B) o M (diagonal excluded for SBM), B = sum_k beta_k X_k
inline
mat pc_expB(poisson_covariates & model, poisson_covariates::network & net, bool zd)
{
    mat E = exp(compute_B(model.beta, net.covariates));
    net.mask_out(E, zd);
    return E;
}

template<>
inline
void e_fixed_step(SBM & membership, poisson_covariates & model, poisson_covariates::network & net, mat & lZ)
{
    const mat & Z = membership.Z;
    mat E = pc_expB(model, net, true);
    lZ += -E * Z * model.lambda.t()
          + net.AZ(Z, true, false) * log(model.lambda).t()
          - E.t() * Z * model.lambda
          + net.AZ(Z, true, true) * log(model.lambda);
}

template<>
inline
void e_fixed_step(SBM_sym & membership, poisson_covariates & model, poisson_covariates::network & net, mat & lZ)
{
    const mat & Z = membership.Z;
    mat E = pc_expB(model, net, true);
    lZ += -E * Z * model.lambda
          + net.AZ(Z, true, false) * log(model.lambda);
}

template<>
inline
void e_fixed_step(LBM & membership, poisson_covariates & model, poisson_covariates::network & net, mat & lZ1, mat & lZ2)
{
    mat E = pc_expB(model, net, false);
    lZ1 += -E * membership.Z2 * model.lambda.t()
           + net.AZ(membership.Z2, false, false) * log(model.lambda).t();
    lZ2 += -E.t() * membership.Z1 * model.lambda
           + net.AZ(membership.Z1, false, true) * log(model.lambda);
}

// PL and, if with_grad, its derivatives in lambda and beta (Za' A Zb and <A,B> without n x n work)
inline
double pc_eval(poisson_covariates & model, poisson_covariates::network & net, const mat & Za, const mat & Zb,
               bool zd, bool with_grad, mat & dlambda, vec & dbeta)
{
    net.update(Za, Zb, zd);
    mat E = pc_expB(model, net, zd);
    mat ZEZ = Za.t() * E * Zb;
    double value = accu(- model.lambda % ZEZ + log(model.lambda) % net.ZAZ)
                   + dot(model.beta, net.AX[zd])
                   - (zd ? net.sum_log_factZD : net.sum_log_fact);
    if(with_grad)
    {
        dlambda = - ZEZ + net.ZAZ / model.lambda;
        mat F = (Za * model.lambda * Zb.t()) % E;
        dbeta.set_size(model.beta.n_elem);
        for(unsigned int k=0; k<dbeta.n_elem; k++)
            dbeta(k) = net.AX[zd](k) - accu(F % net.covariates.slice(k));
    }
    return value;
}

// PL and its gradient for each membership
inline
double pc_eval(poisson_covariates & model, SBM & membership, poisson_covariates::network & net, bool with_grad, vec & g)
{
    mat dlambda; vec dbeta;
    double value = pc_eval(model, net, membership.Z, membership.Z, true, with_grad, dlambda, dbeta);
    if(with_grad) g = join_cols(vectorise(dlambda), dbeta);
    return value;
}

inline
double pc_eval(poisson_covariates & model, SBM_sym & membership, poisson_covariates::network & net, bool with_grad, vec & g)
{
    mat dlambda; vec dbeta;
    double value = pc_eval(model, net, membership.Z, membership.Z, true, with_grad, dlambda, dbeta);
    if(with_grad) g = join_cols(vech(dlambda), dbeta) / 2;
    return value / 2;
}

inline
double pc_eval(poisson_covariates & model, LBM & membership, poisson_covariates::network & net, bool with_grad, vec & g)
{
    mat dlambda; vec dbeta;
    double value = pc_eval(model, net, membership.Z1, membership.Z2, false, with_grad, dlambda, dbeta);
    if(with_grad) g = join_cols(vectorise(dlambda), dbeta);
    return value;
}

#define PC_PL_GRAD(membership_type) \
template<> inline double PL(poisson_covariates & model, membership_type & membership, poisson_covariates::network & net) \
{ vec g; return pc_eval(model, membership, net, false, g); } \
template<> inline vec grad(poisson_covariates & model, membership_type & membership, poisson_covariates::network & net) \
{ vec g; pc_eval(model, membership, net, true, g); return g; }
PC_PL_GRAD(SBM)
PC_PL_GRAD(SBM_sym)
PC_PL_GRAD(LBM)
#undef PC_PL_GRAD
