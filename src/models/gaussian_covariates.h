
/*
 * This is package skeleton for gaussian_covariates model
 *
 * You should delete this header when the gaussian_covariates model is ready for use to avoid
 * any confusion
 */

class gaussian_covariates : public bfgs_model
{
    public:

    class network : public scalar_network
    {
        public:
        cube covariates; // 0 on the missing dyads

        // over the observed dyads ([1]: off the diagonal): <A,A>, <A,X_k>, <X_k,X_l>
        double AA[2];
        vec AX[2];
        mat XX[2];

        // products with the memberships, constant during an M step
        mat Za, Zb, ZAZ, N;
        std::vector<mat> ZXZ;
        bool zd_cached;

        network(Rcpp::List & network_from_R) : scalar_network(static_cast<SEXP>(network_from_R["adjacency"]), false, false)
        {
            Rcpp::List covariates_list = network_from_R["covariates"];
            unsigned int K = covariates_list.size();
            covariates.set_size(adj.n_rows,adj.n_cols,K);
            for(unsigned int k=0; k<K; k++)
            {
                covariates.slice(k) = Rcpp::as<mat>(covariates_list[k]);
                if(has_na) covariates.slice(k) %= mask;
            }
            for(int zd=0; zd<2; zd++)
            {
                double dA = zd ? accu(adj_diag % adj_diag) : 0;
                AA[zd] = sum_square - dA;
                AX[zd].set_size(K);
                XX[zd].set_size(K,K);
                for(unsigned int k=0; k<K; k++)
                {
                    AX[zd](k) = accu(adj % covariates.slice(k)) - (zd ? dot(adj_diag, covariates.slice(k).diag()) : 0);
                    for(unsigned int l=0; l<=k; l++)
                        XX[zd](k,l) = XX[zd](l,k) = accu(covariates.slice(k) % covariates.slice(l))
                            - (zd ? dot(covariates.slice(k).diag(), covariates.slice(l).diag()) : 0);
                }
            }
        }

        // Za' A Zb, Za' M Zb, Za' X_k Zb, recomputed only when the memberships change
        void update(const mat & Za_new, const mat & Zb_new, bool zd)
        {
            if(Za.n_elem > 0 && zd == zd_cached && size(Za) == size(Za_new) && size(Zb) == size(Zb_new)
               && std::equal(Za.begin(), Za.end(), Za_new.begin()) && std::equal(Zb.begin(), Zb.end(), Zb_new.begin()))
                return;
            Za = Za_new; Zb = Zb_new; zd_cached = zd;
            ZAZ = Za.t() * AZ(Zb, zd, false);
            N = ZtMZ(Za, Zb, zd);
            ZXZ.resize(covariates.n_slices);
            for(unsigned int k=0; k<covariates.n_slices; k++)
            {
                mat XZ = covariates.slice(k) * Zb;
                if(zd) XZ -= scale_rows(vec(covariates.slice(k).diag()), Zb);
                ZXZ[k] = Za.t() * XZ;
            }
        }
    };

    // parameters
    unsigned int n_parameters;
    bool symmetric;

    /* Here you must put the gaussian_covariates model parameters */
    mat mu;
    colvec beta;
    double sigma2;

    gaussian_covariates(SBM & membership, gaussian_covariates::network & net)
    {
        const mat & Z = membership.Z;
        mu = (Z.t() * net.AZ(Z, true, false)) / net.ZtMZ(Z, Z, true);

        beta.set_size(net.covariates.n_slices);
        beta.fill(0);

        mat diff = Z * mu * Z.t() - net.adj;
        net.mask_out(diff, true);
        sigma2 = accu(diff % diff)/net.nb_obsZD;

        n_parameters = mu.n_elem + beta.n_elem + 1;
        symmetric = false;
    }
    
    gaussian_covariates(SBM_sym & membership, gaussian_covariates::network & net)
    {
        const mat & Z = membership.Z;
        mu = (Z.t() * net.AZ(Z, true, false)) / net.ZtMZ(Z, Z, true);

        beta.set_size(net.covariates.n_slices);
        beta.fill(0);

        mat diff = Z * mu * Z.t() - net.adj;
        net.mask_out(diff, true);
        sigma2 = accu(diff % diff)/net.nb_obsZD;

        n_parameters = mu.n_rows*(mu.n_rows+1)/2 + beta.n_elem + 1;
        symmetric = true;
    }
    
    gaussian_covariates(LBM & membership, gaussian_covariates::network & net)
    {
        mu = (membership.Z1.t() * net.AZ(membership.Z2, false, false)) / net.ZtMZ(membership.Z1, membership.Z2, false);

        beta.set_size(net.covariates.n_slices);
        beta.fill(0);

        mat diff = membership.Z1 * mu * membership.Z2.t() - net.adj;
        net.mask_out(diff, false);
        sigma2 = accu(diff % diff)/net.nb_obs;

        n_parameters = mu.n_elem + beta.n_elem + 1;
        symmetric = false;
    }

    inline
    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["n_parameters"] = n_parameters;
        values["mu"] = mu;
        values["beta"] = beta;
        values["sigma2"] = sigma2;

        /* Here you must define the export way of your model parameters in the
         * list values. This is this list which is returned to R. */

        return values;
    }

    /* Keep this. When this is not usefull, this is not used. */
    inline vec to_vector();
    gaussian_covariates(SBM &, const vec &);
    gaussian_covariates(SBM_sym &, const vec &);
    gaussian_covariates(LBM &, const vec &);
};




/* Function for the model.
 */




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

// template<>
// inline
// double m_step(SBM & membership,
//               gaussian_covariates & model,
//               gaussian_covariates::network & net)
// {
// }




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

// template<>
// inline
// double m_step(SBM_sym & membership,
//               gaussian_covariates & model,
//               gaussian_covariates::network & net)
// {
// }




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

// template<>
// inline
// double m_step(LBM & membership,
//               gaussian_covariates & model,
//               gaussian_covariates::network & net)
// {
// }




/* If one of the following specialization
 *     - m_step(LBM &, gaussian_covariates &, gaussian_covariates::network)
 *     - m_step(SBM &, gaussian_covariates &, gaussian_covariates::network)
 *     - m_step(SBM_sym &, gaussian_covariates &, gaussian_covariates::network)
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

inline
vec gaussian_covariates::to_vector()
{
    vec out(n_parameters);
    vec vmu = (symmetric) ? vech(mu) : reshape(mu,mu.n_elem,1);

    out.subvec(0,vmu.n_elem-1) = vmu;
    out.subvec(vmu.n_elem,n_parameters-2) = beta;
    out(n_parameters-1) = sigma2;
    return(out);
}




/* If m_step(SBM &, gaussian_covariates &, gaussian_covariates::network) is not defined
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

gaussian_covariates::gaussian_covariates(SBM & membership, const vec & vectorized)
{
    unsigned int Q=membership.Z.n_cols;
    mu = reshape(vectorized.subvec(0,Q*Q-1),Q,Q);
    beta = vectorized.subvec(Q*Q,vectorized.n_elem-2);
    sigma2 = vectorized(vectorized.n_elem-1);

    n_parameters = vectorized.n_elem;
    symmetric = false;
}




/* If m_step(SBM_sym &, gaussian_covariates &, gaussian_covariates::network) is not defined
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

gaussian_covariates::gaussian_covariates(SBM_sym & membership, const vec & vectorized)
{
    unsigned int Q=membership.Z.n_cols;
    mu = unvech(vectorized.subvec(0,Q*(Q+1)/2-1));
    beta = vectorized.subvec(Q*(Q+1)/2,vectorized.n_elem-2);
    sigma2 = vectorized(vectorized.n_elem-1);

    n_parameters = vectorized.n_elem;
    symmetric = true;
}




/* If m_step(LBM &, gaussian_covariates &, gaussian_covariates::network) is not defined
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

gaussian_covariates::gaussian_covariates(LBM & membership, const vec & vectorized)
{
    unsigned int Q1=membership.Z1.n_cols;
    unsigned int Q2=membership.Z2.n_cols;
    mu = reshape(vectorized.subvec(0,Q1*Q2-1),Q1,Q2);
    beta = vectorized.subvec(Q1*Q2,vectorized.n_elem-2);
    sigma2 = vectorized(vectorized.n_elem-1);

    n_parameters = vectorized.n_elem;
    symmetric=false;
}




/* If one of the following specialization
 *     - m_step(LBM &, gaussian_covariates &, gaussian_covariates::network)
 *     - m_step(SBM &, gaussian_covariates &, gaussian_covariates::network)
 *     - m_step(SBM_sym &, gaussian_covariates &, gaussian_covariates::network)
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
double maximum_step_in_direction(membership_type & membership, gaussian_covariates & model, gaussian_covariates::network & net, vec & direction)
{
    double ds2 = direction(direction.n_elem-1);
    if(ds2>=0)
        return 1;

    double a = -model.sigma2/ds2;

    if(a<1)
        return a;
    
    return 1;
}




/* If one of the following specialization
 *     - grad(gaussian_covariates &, LBM &, gaussian_covariates::network)
 *     - grad(gaussian_covariates &, SBM &, gaussian_covariates::network)
 *     - grad(gaussian_covariates &, SBM_sym &, gaussian_covariates::network)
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
// vec grad_logf(gaussian_covariates & model,
//               gaussian_covariates::network & net,
//               unsigned int i,
//               unsigned int j,
//               unsigned int q,
//               unsigned int l)
// {
// }




/* If grad_logf(gaussian_covariates &,
 *         gaussian_covariates::network &,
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
// double grad_logf(gaussian_covariates & model,
//                  gaussian_covariates::network & net,
//                  unsigned int i,
//                  unsigned int j,
//                  unsigned int q,
//                  unsigned int l,
//                  unsigned int k)
// {
// }




/* If one of the following specialization
 *     - PL(gaussian_covariates &, SBM &, gaussian_covariates::network)
 *     - PL(gaussian_covariates &, SBM_sym &, gaussian_covariates::network)
 *     - PL(gaussian_covariates &, LBM &, gaussian_covariates::network)
 *   is Usefull and not definied
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * logf(i,j,q,l) see notations.
 */

// inline
// double logf(gaussian_covariates & model,
//             gaussian_covariates::network & net,
//             unsigned int i,
//             unsigned int j,
//             unsigned int q,
//             unsigned int l)
// {
// }



// Matrix forms: R = (A - B) o M (diagonal excluded for SBM), B = sum_k beta_k X_k
inline
mat gc_residuals(gaussian_covariates & model, gaussian_covariates::network & net, bool zd)
{
    mat R = net.adj - compute_B(model.beta, net.covariates);
    net.mask_out(R, zd);
    return R;
}

template<>
inline
void e_fixed_step(SBM & membership, gaussian_covariates & model, gaussian_covariates::network & net, mat & lZ)
{
    const mat & Z = membership.Z;
    mat R = gc_residuals(model, net, true);
    lZ += 1.0/(2*model.sigma2) * (
            - net.MZ(Z, true, false) * (model.mu.t() % model.mu.t())
            + 2 * R * Z * model.mu.t()
            - net.MZ(Z, true, true) * (model.mu % model.mu)
            + 2 * R.t() * Z * model.mu
        );
}

template<>
inline
void e_fixed_step(SBM_sym & membership, gaussian_covariates & model, gaussian_covariates::network & net, mat & lZ)
{
    const mat & Z = membership.Z;
    mat R = gc_residuals(model, net, true);
    lZ += 1.0/(2*model.sigma2) * (
            - net.MZ(Z, true, false) * (model.mu % model.mu)
            + 2 * R * Z * model.mu
        );
}

template<>
inline
void e_fixed_step(LBM & membership, gaussian_covariates & model, gaussian_covariates::network & net, mat & lZ1, mat & lZ2)
{
    mat R = gc_residuals(model, net, false);
    lZ1 += 1.0/(2*model.sigma2) * (
            - net.MZ(membership.Z2, false, false) * (model.mu.t() % model.mu.t())
            + 2 * R * membership.Z2 * model.mu.t()
        );
    lZ2 += 1.0/(2*model.sigma2) * (
            - net.MZ(membership.Z1, false, true) * (model.mu % model.mu)
            + 2 * R.t() * membership.Z1 * model.mu
        );
}

// PL and, if with_grad, its derivatives in mu, beta and sigma2: R = (A - B) o M is not built,
// the n x n sums come from the Gram quantities of the network and the products with Z
inline
double gc_eval(gaussian_covariates & model, gaussian_covariates::network & net, const mat & Za, const mat & Zb,
               bool zd, bool with_grad, mat & dmu, vec & dbeta, double & dsigma2)
{
    net.update(Za, Zb, zd);
    const vec & beta = model.beta;
    mat S = net.ZAZ; // Za' R Zb
    for(unsigned int k=0; k<beta.n_elem; k++)
        S -= beta(k) * net.ZXZ[k];
    double RR = net.AA[zd] - 2 * dot(beta, net.AX[zd]) + as_scalar(beta.t() * net.XX[zd] * beta); // <R,R>
    double nb_obs = zd ? net.nb_obsZD : net.nb_obs;
    double inner = RR + accu((model.mu % model.mu) % net.N - 2 * model.mu % S);
    if(with_grad)
    {
        dmu = 1.0/model.sigma2 * (S - net.N % model.mu);
        vec RX = net.AX[zd] - net.XX[zd] * beta; // <R,X_k>
        dbeta.set_size(beta.n_elem);
        for(unsigned int k=0; k<beta.n_elem; k++)
            dbeta(k) = 1.0/model.sigma2 * (RX(k) - accu(model.mu % net.ZXZ[k]));
        dsigma2 = -.5*nb_obs/model.sigma2 + 1.0/(2*model.sigma2*model.sigma2)*inner;
    }
    return -.5*nb_obs*log(2*M_PI*model.sigma2) - 1.0/(2*model.sigma2)*inner;
}

// PL and its gradient for each membership
inline
double gc_eval(gaussian_covariates & model, SBM & membership, gaussian_covariates::network & net, bool with_grad, vec & g)
{
    mat dmu; vec dbeta; double dsigma2;
    double value = gc_eval(model, net, membership.Z, membership.Z, true, with_grad, dmu, dbeta, dsigma2);
    if(with_grad) g = join_cols(vectorise(dmu), dbeta, vec({dsigma2}));
    return value;
}

inline
double gc_eval(gaussian_covariates & model, SBM_sym & membership, gaussian_covariates::network & net, bool with_grad, vec & g)
{
    mat dmu; vec dbeta; double dsigma2;
    double value = gc_eval(model, net, membership.Z, membership.Z, true, with_grad, dmu, dbeta, dsigma2);
    if(with_grad) g = join_cols(vech(dmu), .5*dbeta, vec({.5*dsigma2})); // i < j
    return .5*value;
}

inline
double gc_eval(gaussian_covariates & model, LBM & membership, gaussian_covariates::network & net, bool with_grad, vec & g)
{
    mat dmu; vec dbeta; double dsigma2;
    double value = gc_eval(model, net, membership.Z1, membership.Z2, false, with_grad, dmu, dbeta, dsigma2);
    if(with_grad) g = join_cols(vectorise(dmu), dbeta, vec({dsigma2}));
    return value;
}

#define GC_PL_GRAD(membership_type) \
template<> inline double PL(gaussian_covariates & model, membership_type & membership, gaussian_covariates::network & net) \
{ vec g; return gc_eval(model, membership, net, false, g); } \
template<> inline vec grad(gaussian_covariates & model, membership_type & membership, gaussian_covariates::network & net) \
{ vec g; gc_eval(model, membership, net, true, g); return g; }
GC_PL_GRAD(SBM)
GC_PL_GRAD(SBM_sym)
GC_PL_GRAD(LBM)
#undef GC_PL_GRAD
