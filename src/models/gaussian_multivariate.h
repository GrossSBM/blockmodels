/*
 * Multivariate gaussian network: the d layers of a dyad are a gaussian vector,
 * of mean mu(q,l) in the block pair (q,l) and of covariance Sigma, common to
 * all the block pairs.
 *
 * Missing values (NA), see notes/NA_dependent_multiplex.tex: the missingness
 * is assumed ignorable (MAR). A dyad with observed layers O contributes
 * through the marginal density of y^O, N(mu^O(q,l), Sigma_OO); a dyad
 * observed on no layer does not contribute. The dyads are grouped by their
 * set O of observed layers. The M step has no closed form: it is done by
 * inner EM iterations (conditional mean and covariance of the missing
 * coordinates), warm started from the parameters of the previous M step;
 * they only need sufficient statistics computed once per M step.
 *
 * Without NA, the E and M steps are the closed forms of the complete data.
 */

class gaussian_multivariate
{
    public:

    class network : public multivariate_network
    {
        public:
        // With NA (has_na), the missing values are set to 0 in adj and each
        // layer is centred on the mean of its observed values, offset (zeros
        // without NA), for the numerical stability of the sums of squares.
        bool has_na;
        vec offset;
        // the sets O of observed layers occurring in the data (dyads observed
        // on at least one layer): observed and missing layers
        field<uvec> obs_layers;
        field<uvec> mis_layers;
        // indicator B^O of the dyads of observed set O, and its diagonal
        field<mat> B;
        field<vec> B_diag;
        // number of these dyads (ZD: off the diagonal)
        vec n_dyads;
        vec n_dyadsZD;
        // sum of y^O y^O' over these dyads (ZD: off the diagonal)
        field<mat> G;
        field<mat> GZD;

        network(Rcpp::List & network_from_R) : multivariate_network(network_from_R)
        {
            unsigned int L = adj.n_slices;
            unsigned int n_rows = adj.n_rows;
            uword N = (uword) adj.n_rows * adj.n_cols;
            offset.zeros(L);
            has_na = !adj.is_finite();
            if(!has_na) return;

            // observed set of each dyad (bit k for the layer k)
            std::vector<uword> code(N);
            std::map<uword, uword> index; // observed set -> its index (ordered)
            for(uword e=0; e<N; e++)
            {
                uword o = 0;
                for(unsigned int k=0; k<L; k++)
                    if(std::isfinite(adj(e % n_rows, e / n_rows, k)))
                        o |= ((uword) 1) << k;
                code[e] = o;
                if(o != 0) index[o] = 0;
            }
            if(index.empty())
                Rcpp::stop("No valid edges in adjacency matrices. They are all NAs.");

            for(unsigned int k=0; k<L; k++)
            {
                mat & a = adj.slice(k);
                uvec observed = find_finite(a);
                if(observed.n_elem == 0)
                    Rcpp::stop("The layer " + std::to_string(k+1) + " has no observed value. They are all NAs.");
                offset(k) = mean(vec(a.elem(observed)));
                a.transform( [&](double x) { return std::isfinite(x) ? x - offset(k) : 0.0; } );
                adj_diag.col(k) = a.diag();
            }

            uword n_sets = 0;
            for(auto & it : index) it.second = n_sets++;
            obs_layers.set_size(n_sets);
            mis_layers.set_size(n_sets);
            B.set_size(n_sets);
            B_diag.set_size(n_sets);
            n_dyads.set_size(n_sets);
            n_dyadsZD.set_size(n_sets);
            G.set_size(n_sets);
            GZD.set_size(n_sets);
            field<mat> G_diag(n_sets);
            for(auto & it : index)
            {
                uword i = it.second;
                std::vector<uword> o, m;
                for(unsigned int k=0; k<L; k++)
                    ((it.first >> k) & 1U ? o : m).push_back(k);
                obs_layers(i) = conv_to<uvec>::from(o);
                mis_layers(i) = conv_to<uvec>::from(m);
                B(i).zeros(adj.n_rows, adj.n_cols);
                G(i).zeros(o.size(), o.size());
                G_diag(i).zeros(o.size(), o.size());
            }

            for(uword e=0; e<N; e++)
            {
                if(code[e] == 0) continue;
                uword i = index[code[e]];
                unsigned int r = e % n_rows, c = e / n_rows;
                B(i)(e) = 1;
                const uvec & o = obs_layers(i);
                for(uword a=0; a<o.n_elem; a++)
                    for(uword b=0; b<=a; b++)
                    {
                        double yy = adj(r, c, o(a)) * adj(r, c, o(b));
                        G(i)(a, b) += yy;
                        if(r == c) G_diag(i)(a, b) += yy;
                    }
            }

            for(uword i=0; i<n_sets; i++)
            {
                G(i) = symmatl(G(i));
                GZD(i) = G(i) - symmatl(G_diag(i));
                B_diag(i) = B(i).diag();
                n_dyads(i) = accu(B(i));
                n_dyadsZD(i) = n_dyads(i) - accu(B_diag(i));
            }
        }

        // number of dyads of the observed set i used (zd: off the diagonal)
        double n_used(uword i, bool zd) const
        {
            return zd ? n_dyadsZD(i) : n_dyads(i);
        }

        // B^O Z, or B^O' Z if t (zd: diagonal excluded)
        mat BZ(uword i, const mat & Z, bool zd, bool t) const
        {
            mat out = t ? mat(B(i).t() * Z) : mat(B(i) * Z);
            if(zd) out -= Z.each_col() % B_diag(i);
            return out;
        }

        // Za' (B^O o Y^m) Zb, m the a-th observed layer of O (zd: diagonal excluded)
        mat ZtBYZ(uword i, uword a, const mat & Za, const mat & Zb, bool zd) const
        {
            mat BY = B(i) % adj.slice(obs_layers(i)(a));
            if(zd) BY.diag().zeros();
            return Za.t() * BY * Zb;
        }
    };

    // parameters
    unsigned int n_parameters;

    /* Here you must put the gaussian_multivariate model parameters */
    cube mu;
    mat Sigma;
    mat iL; // This is not a parameter, iL^T * iL = inv(Sigma)
            // iL is chol decompo of inv(Sigma)

    // With NA, mu is the mean of the centred layers: offset (the centring of
    // the layers, net.offset) is added back in export_to_R
    vec offset;

    // true once the parameters have been set by an M step (warm start of the
    // inner iterations of the M step with missing values)
    bool fitted;

    gaussian_multivariate(SBM & membership, gaussian_multivariate::network & net)
    {
        n_parameters = membership.Z.n_cols * membership.Z.n_cols * net.adj.n_slices + net.adj.n_slices * (net.adj.n_slices + 1) / 2; // Sigma is symmetric
        mu.set_size(membership.Z.n_cols, membership.Z.n_cols, net.adj.n_slices);
        Sigma.set_size(net.adj.n_slices, net.adj.n_slices);
        iL.set_size(net.adj.n_slices, net.adj.n_slices);
        offset = net.offset;
        fitted = false;
    }

    gaussian_multivariate(SBM_sym & membership, gaussian_multivariate::network & net)
    {
        n_parameters = membership.Z.n_cols * (membership.Z.n_cols+1)/2 * net.adj.n_slices + net.adj.n_slices * (net.adj.n_slices + 1) / 2; // Sigma is symmetric
        mu.set_size(membership.Z.n_cols, membership.Z.n_cols, net.adj.n_slices);
        Sigma.set_size(net.adj.n_slices, net.adj.n_slices);
        iL.set_size(net.adj.n_slices, net.adj.n_slices);
        offset = net.offset;
        fitted = false;
    }

    gaussian_multivariate(LBM & membership, gaussian_multivariate::network & net)
    {
        n_parameters = membership.Z1.n_cols * membership.Z2.n_cols * net.adj.n_slices + net.adj.n_slices * (net.adj.n_slices + 1) / 2; // Sigma is symmetric
        mu.set_size(membership.Z1.n_cols, membership.Z2.n_cols, net.adj.n_slices);
        Sigma.set_size(net.adj.n_slices, net.adj.n_slices);
        iL.set_size(net.adj.n_slices, net.adj.n_slices);
        offset = net.offset;
        fitted = false;
    }

    inline
    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["n_parameters"] = n_parameters;

        values["Sigma"] = Sigma;
        Rcpp::List mu_as_list(mu.n_slices);
        for(unsigned int k=0;k<mu.n_slices;k++)
        {
            mu_as_list[k]=mat(mu.slice(k) + offset(k));
        }
        values["mu"] = mu_as_list;

        return values;
    }

    /* Keep this. When this is not usefull, this is not used. */
    inline vec to_vector();
    gaussian_multivariate(SBM &, const vec &);
    gaussian_multivariate(SBM_sym &, const vec &);
    gaussian_multivariate(LBM &, const vec &);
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



/******************************************************************************
 * Missing values
 *
 * For the observed set O of a dyad, W^O = inv(Sigma_OO) and
 *   log f^O(y^O; q,l) = - |O|/2 log(2 pi) - 1/2 log|Sigma_OO| - 1/2 y^O' W^O y^O
 *                       + y^O' W^O mu^O(q,l) - 1/2 mu^O(q,l)' W^O mu^O(q,l)
 * where only the last two terms depend on the blocks.
 *
 * Sufficient statistics of an M step, for each observed set O (index i):
 *   N(i)          = Za' B^O Zb, expected numbers of dyads in the block pairs
 *   S(i).slice(a) = Za' (B^O o Y^{O_a}) Zb, expected sums of the a-th
 *                   observed layer
 *   G(i) (ZD)     = sum of y^O y^O' over the dyads of O (no memberships)
 * (zd: diagonal excluded, for SBM and SBM_sym)
 ******************************************************************************/

/* Observed log-likelihood, expected under the memberships:
 * sum over the dyads of E[log f^O(y^O)] */
inline
double gm_na_PL(const cube & mu,
                const mat & Sigma,
                const gaussian_multivariate::network & net,
                const field<mat> & N,
                const field<cube> & S,
                bool zd)
{
    double PL = 0;
    for(uword i=0; i<net.obs_layers.n_elem; i++)
    {
        double n_O = net.n_used(i, zd);
        if(n_O == 0) continue;
        const uvec & o = net.obs_layers(i);
        mat S_OO = Sigma.submat(o, o);
        mat W = inv_sympd(S_OO);
        PL += -.5 * n_O * (o.n_elem * log(2*M_PI) + log_det_sympd(S_OO))
              -.5 * accu(W % (zd ? net.GZD(i) : net.G(i)));
        for(uword a=0; a<o.n_elem; a++)
            for(uword b=0; b<o.n_elem; b++)
                PL += W(a, b) * ( accu(S(i).slice(a) % mu.slice(o(b)))
                                  - .5 * accu(N(i) % mu.slice(o(a)) % mu.slice(o(b))) );
    }
    return PL;
}

/* Start of the inner iterations: available-case means of the layers in the
 * block pairs, and diagonal Sigma of the available-case within-block variances */
inline
void gm_na_start(cube & mu,
                 mat & Sigma,
                 const gaussian_multivariate::network & net,
                 const field<mat> & N,
                 const field<cube> & S,
                 bool zd)
{
    unsigned int L = mu.n_slices;
    Sigma.zeros(L, L);
    for(unsigned int k=0; k<L; k++)
    {
        mat sum_y(mu.n_rows, mu.n_cols, fill::zeros), n_y(mu.n_rows, mu.n_cols, fill::zeros);
        double sum_y2 = 0, n_k = 0;
        for(uword i=0; i<net.obs_layers.n_elem; i++)
        {
            if(net.n_used(i, zd) == 0) continue;
            const uvec a = find(net.obs_layers(i) == k);
            if(a.n_elem == 0) continue;
            sum_y += S(i).slice(a(0));
            n_y += N(i);
            sum_y2 += (zd ? net.GZD(i) : net.G(i))(a(0), a(0));
            n_k += net.n_used(i, zd);
        }
        if(n_k == 0)
            Rcpp::stop("The layer " + std::to_string(k+1) + " has no observed value off the diagonal.");
        mu.slice(k) = sum_y / n_y;
        double v = (sum_y2 - accu(n_y % mu.slice(k) % mu.slice(k))) / n_k;
        if(!(v > 0))
            v = 1e-8 * std::max(1.0, sum_y2 / n_k);
        Sigma(k, k) = v;
    }
}

/* One EM iteration (notes, M step of the gaussian model): for a dyad of
 * observed set O, missing set M, in the block pair (q,l), the conditional mean
 * of y given y^O is
 *     yhat = T^O y^O + b(q,l),   T^O = [I ; K] (rows O ; rows M),
 *     K = Sigma_MO inv(Sigma_OO),   b(q,l) = [0 ; mu^M(q,l) - K mu^O(q,l)],
 * and its conditional covariance C^O is Sigma_MM - K Sigma_OM on M x M. Then
 *     mu(q,l) = sum of the expected yhat / N(q,l),
 *     Sigma   = (sum of the expected yhat yhat' + C^O - sum_ql N(q,l) mu mu') / n.
 * With U(q,l) = T^O S(q,l) (the expected sums of T^O y^O), the expected sum of
 * the yhat yhat' over the dyads of O is
 *     T^O G T^O' + sum_ql [ U b' + b U' + N(q,l) b b' ]. */
inline
void gm_na_em_step(cube & mu,
                   mat & Sigma,
                   const gaussian_multivariate::network & net,
                   const field<mat> & N,
                   const field<cube> & S,
                   bool zd)
{
    unsigned int L = mu.n_slices;
    cube sum_yhat(mu.n_rows, mu.n_cols, L, fill::zeros);
    mat N_tot(mu.n_rows, mu.n_cols, fill::zeros);
    mat SS(L, L, fill::zeros);
    double n_tot = 0;

    for(uword i=0; i<net.obs_layers.n_elem; i++)
    {
        double n_O = net.n_used(i, zd);
        if(n_O == 0) continue;
        const uvec & o = net.obs_layers(i);
        const uvec & m = net.mis_layers(i);
        mat W = inv_sympd(Sigma.submat(o, o));

        N_tot += N(i);
        n_tot += n_O;

        cube U(mu.n_rows, mu.n_cols, L, fill::zeros);
        cube b(mu.n_rows, mu.n_cols, L, fill::zeros);
        mat T(L, o.n_elem, fill::zeros);
        for(uword a=0; a<o.n_elem; a++)
        {
            U.slice(o(a)) = S(i).slice(a);
            T(o(a), a) = 1;
        }
        if(m.n_elem > 0)
        {
            mat K = Sigma.submat(m, o) * W;
            T.rows(m) = K;
            SS.submat(m, m) += n_O * (Sigma.submat(m, m) - K * Sigma.submat(o, m));
            for(uword r=0; r<m.n_elem; r++)
            {
                mat Ks(mu.n_rows, mu.n_cols, fill::zeros), Kmu(mu.n_rows, mu.n_cols, fill::zeros);
                for(uword a=0; a<o.n_elem; a++)
                {
                    Ks += K(r, a) * S(i).slice(a);
                    Kmu += K(r, a) * mu.slice(o(a));
                }
                U.slice(m(r)) = Ks;
                b.slice(m(r)) = mu.slice(m(r)) - Kmu;
            }
        }

        SS += T * (zd ? net.GZD(i) : net.G(i)) * T.t();
        for(unsigned int k=0; k<L; k++)
            sum_yhat.slice(k) += U.slice(k) + N(i) % b.slice(k);
        for(uword r=0; r<m.n_elem; r++)
            for(unsigned int k=0; k<L; k++)
            {
                // b is null on the observed layers
                double cross = accu(U.slice(k) % b.slice(m(r)));
                SS(k, m(r)) += cross;
                SS(m(r), k) += cross;
            }
        for(uword r=0; r<m.n_elem; r++)
            for(uword s=0; s<m.n_elem; s++)
                SS(m(r), m(s)) += accu(N(i) % b.slice(m(r)) % b.slice(m(s)));
    }

    for(unsigned int k=0; k<L; k++)
        mu.slice(k) = sum_yhat.slice(k) / N_tot;
    for(unsigned int k1=0; k1<L; k1++)
        for(unsigned int k2=0; k2<L; k2++)
            SS(k1, k2) -= accu(N_tot % mu.slice(k1) % mu.slice(k2));
    Sigma = SS / n_tot;
    Sigma = .5 * (Sigma + Sigma.t());
}

/* M step with NA: sufficient statistics, then inner EM iterations to
 * convergence, warm started from the previous parameters. Returns PL. */
inline
double gm_na_m_step(const mat & Za,
                    const mat & Zb,
                    gaussian_multivariate & model,
                    gaussian_multivariate::network & net,
                    bool zd)
{
    uword n_sets = net.obs_layers.n_elem;
    field<mat> N(n_sets);
    field<cube> S(n_sets);
    for(uword i=0; i<n_sets; i++)
    {
        if(net.n_used(i, zd) == 0) continue;
        const uvec & o = net.obs_layers(i);
        N(i) = Za.t() * net.BZ(i, Zb, zd, false);
        S(i).set_size(Za.n_cols, Zb.n_cols, o.n_elem);
        for(uword a=0; a<o.n_elem; a++)
            S(i).slice(a) = net.ZtBYZ(i, a, Za, Zb, zd);
    }

    bool warm = model.fitted;
    model.fitted = true;
    if(!warm)
        gm_na_start(model.mu, model.Sigma, net, N, S, zd);
    double PL = gm_na_PL(model.mu, model.Sigma, net, N, S, zd);
    if(!std::isfinite(PL))
    {
        gm_na_start(model.mu, model.Sigma, net, N, S, zd);
        PL = gm_na_PL(model.mu, model.Sigma, net, N, S, zd);
    }

    for(unsigned int it=0; it<INNER_EM_ITER_MAX; it++)
    {
        gm_na_em_step(model.mu, model.Sigma, net, N, S, zd);
        double PL_new = gm_na_PL(model.mu, model.Sigma, net, N, S, zd);
        double gain = PL_new - PL;
        PL = PL_new;
        if(gain <= TOL_INNER_EM * std::max(1.0, std::abs(PL)))
            break;
    }

    model.iL = chol( inv_sympd( model.Sigma ));
    return PL;
}

/* E step with NA: the whitened layers
 *   Yt^m = sum_O B^O o sum_{m' in O} W^O(m,m') Y^m'   (m in O; diagonal set to 0 if zd)
 * and, for each observed set O, c^O(q,l) = mu^O(q,l)' W^O mu^O(q,l), so that
 *   sum_{jl} Z_{jl} logf(i,j,q,l) = [ sum_m Yt^m Z mu^m' - 1/2 sum_O B^O Z c^O' ]_{iq} + const_i */
inline
void gm_na_whiten(const gaussian_multivariate & model,
                  const gaussian_multivariate::network & net,
                  bool zd,
                  cube & Yt,
                  field<mat> & c)
{
    Yt.zeros(net.adj.n_rows, net.adj.n_cols, net.adj.n_slices);
    c.set_size(net.obs_layers.n_elem);
    for(uword i=0; i<net.obs_layers.n_elem; i++)
    {
        if(net.n_used(i, zd) == 0) continue;
        const uvec & o = net.obs_layers(i);
        mat W = inv_sympd(model.Sigma.submat(o, o));
        c(i).zeros(model.mu.n_rows, model.mu.n_cols);
        for(uword a=0; a<o.n_elem; a++)
        {
            mat t(net.adj.n_rows, net.adj.n_cols, fill::zeros);
            for(uword b=0; b<o.n_elem; b++)
            {
                t += W(a, b) * net.adj.slice(o(b));
                c(i) += W(a, b) * (model.mu.slice(o(a)) % model.mu.slice(o(b)));
            }
            Yt.slice(o(a)) += net.B(i) % t;
        }
    }
    if(zd)
        for(unsigned int k=0; k<Yt.n_slices; k++)
            Yt.slice(k).diag().zeros();
}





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
                  gaussian_multivariate & model,
                  gaussian_multivariate::network & net,
                  mat & lZ)
{
    if(net.has_na)
    {
        cube Yt;
        field<mat> c;
        gm_na_whiten(model, net, true, Yt, c);
        for(unsigned int k=0;k<net.adj.n_slices;k++)
            lZ += Yt.slice(k) * membership.Z * model.mu.slice(k).t()
                + Yt.slice(k).t() * membership.Z * model.mu.slice(k);
        for(uword i=0; i<net.obs_layers.n_elem; i++)
        {
            if(net.n_used(i, true) == 0) continue;
            lZ -= .5 * (net.BZ(i, membership.Z, true, false) * c(i).t()
                        + net.BZ(i, membership.Z, true, true) * c(i));
        }
        return;
    }

    cube X_tilde = whiten_zd(model.iL, net);
    cube mu_tilde = apply_matrix_on_tubes(model.iL, model.mu);

    for(unsigned int k=0;k<net.adj.n_slices;k++)
    {
        lZ += .5 * (
                - net.onesZ(membership.Z, membership.Z.n_rows, true) * (mu_tilde.slice(k).t() % mu_tilde.slice(k).t())
                + 2 * X_tilde.slice(k) * membership.Z * mu_tilde.slice(k).t()
                - net.onesZ(membership.Z, membership.Z.n_rows, true) * (mu_tilde.slice(k) % mu_tilde.slice(k))
                + 2 * X_tilde.slice(k).t() * membership.Z * mu_tilde.slice(k));
    }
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
                  gaussian_multivariate & model,
                  gaussian_multivariate::network & net,
                  mat & lZ)
{
    if(net.has_na)
    {
        cube Yt;
        field<mat> c;
        gm_na_whiten(model, net, true, Yt, c);
        for(unsigned int k=0;k<net.adj.n_slices;k++)
            lZ += Yt.slice(k) * membership.Z * model.mu.slice(k).t();
        for(uword i=0; i<net.obs_layers.n_elem; i++)
        {
            if(net.n_used(i, true) == 0) continue;
            lZ -= .5 * net.BZ(i, membership.Z, true, false) * c(i).t();
        }
        return;
    }

    cube X_tilde = whiten_zd(model.iL, net);
    cube mu_tilde = apply_matrix_on_tubes(model.iL, model.mu);

    for(unsigned int k=0;k<net.adj.n_slices;k++)
    {
        lZ +=  .5 * (
                - net.onesZ(membership.Z, membership.Z.n_rows, true) * (mu_tilde.slice(k).t() % mu_tilde.slice(k).t())
                + 2 * X_tilde.slice(k) * membership.Z * mu_tilde.slice(k).t());
    }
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
                  gaussian_multivariate & model,
                  gaussian_multivariate::network & net,
                  mat & lZ1,
                  mat & lZ2)
{
    if(net.has_na)
    {
        cube Yt;
        field<mat> c;
        gm_na_whiten(model, net, false, Yt, c);
        for(unsigned int k=0;k<net.adj.n_slices;k++)
        {
            lZ1 += Yt.slice(k) * membership.Z2 * model.mu.slice(k).t();
            lZ2 += Yt.slice(k).t() * membership.Z1 * model.mu.slice(k);
        }
        for(uword i=0; i<net.obs_layers.n_elem; i++)
        {
            lZ1 -= .5 * net.BZ(i, membership.Z2, false, false) * c(i).t();
            lZ2 -= .5 * net.BZ(i, membership.Z1, false, true) * c(i);
        }
        return;
    }

    cube X_tilde = apply_matrix_on_tubes(model.iL, net.adj);
    cube mu_tilde = apply_matrix_on_tubes(model.iL, model.mu);

    for(unsigned int k=0;k<net.adj.n_slices;k++)
    {
        lZ1 += .5 * (
                - net.onesZ(membership.Z2, membership.Z1.n_rows, false) * (mu_tilde.slice(k).t() % mu_tilde.slice(k).t())
                + 2 * X_tilde.slice(k) * membership.Z2 * mu_tilde.slice(k).t());
        lZ2 += .5 * (
                - net.onesZ(membership.Z1, membership.Z2.n_rows, false) * (mu_tilde.slice(k) % mu_tilde.slice(k))
                + 2 * X_tilde.slice(k).t() * membership.Z1 * mu_tilde.slice(k));
    }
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

template<>
inline
double m_step(SBM & membership,
              gaussian_multivariate & model,
              gaussian_multivariate::network & net)
{
    if(net.has_na)
        return gm_na_m_step(membership.Z, membership.Z, model, net, true);

    mat provdiv = net.ZtOZ(membership.Z, membership.Z, true);
    for(unsigned int k=0; k<net.adj.n_slices;k++)
    {
        model.mu.slice(k) = (membership.Z.t() * net.AkZ(k, membership.Z, true, false))
                            /
                            provdiv;
    }

    cube residual(net.adj.n_rows,net.adj.n_cols,net.adj.n_slices);
    for(unsigned int k=0;k<net.adj.n_slices;k++)
        residual.slice(k) = fill_diag(net.adj.slice(k) - membership.Z * model.mu.slice(k) * membership.Z.t(),0);

    for(unsigned int k1=0;k1<net.adj.n_slices;k1++)
        for(unsigned int k2=0;k2<net.adj.n_slices;k2++)
            model.Sigma(k1,k2) = 1.0 / (net.adj.n_rows * (net.adj.n_cols - 1) ) *
                accu(residual.slice(k1) % residual.slice(k2));

    // just to be sure:
    model.Sigma = .5 * (model.Sigma + model.Sigma.t());
    model.iL = chol( inv_sympd( model.Sigma ));

    cube X_tilde = whiten_zd(model.iL, net);
    cube mu_tilde = apply_matrix_on_tubes(model.iL, model.mu);

    double PL= -.5*(membership.Z.n_rows * (membership.Z.n_rows-1) * net.adj.n_slices)*log(2*M_PI);
    PL += -.5*(membership.Z.n_rows * (membership.Z.n_rows-1)) * log( det(model.Sigma));
    PL += -.5 * accu(X_tilde % X_tilde);

    for(unsigned int k=0;k<net.adj.n_slices;k++)
        PL += -.5 * accu(
                    (mu_tilde.slice(k) % mu_tilde.slice(k))
                    %
                    (net.ZtOZ(membership.Z, membership.Z, true))
                    )
               + accu(
                    mu_tilde.slice(k)
                    %
                    (membership.Z.t() * X_tilde.slice(k) * membership.Z)
                    );

    return PL;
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
              gaussian_multivariate & model,
              gaussian_multivariate::network & net)
{
    return m_step<SBM>(membership,model,net)/2;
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
              gaussian_multivariate & model,
              gaussian_multivariate::network & net)
{
    if(net.has_na)
        return gm_na_m_step(membership.Z1, membership.Z2, model, net, false);

    mat provdiv = net.ZtOZ(membership.Z1, membership.Z2, false);
    for(unsigned int k=0; k<net.adj.n_slices;k++)
    {
        model.mu.slice(k) = (membership.Z1.t() * net.adj.slice(k) * membership.Z2)
                            /
                            provdiv;
    }

    cube residual(net.adj.n_rows,net.adj.n_cols,net.adj.n_slices);
    for(unsigned int k=0;k<net.adj.n_slices;k++)
        residual.slice(k) = net.adj.slice(k) - membership.Z1 * model.mu.slice(k) * membership.Z2.t();

    for(unsigned int k1=0;k1<net.adj.n_slices;k1++)
        for(unsigned int k2=0;k2<net.adj.n_slices;k2++)
            model.Sigma(k1,k2) = 1.0 / (net.adj.n_rows * net.adj.n_cols ) *
                accu(residual.slice(k1) % residual.slice(k2));

    // just to be sure:
    model.Sigma = .5 * (model.Sigma + model.Sigma.t());
    model.iL = chol( inv_sympd( model.Sigma ));

    cube X_tilde = apply_matrix_on_tubes(model.iL, net.adj);
    cube mu_tilde = apply_matrix_on_tubes(model.iL, model.mu);

    double PL= -.5*(membership.Z1.n_rows * membership.Z2.n_rows * net.adj.n_slices)*log(2*M_PI);
    PL += -.5*(membership.Z1.n_rows * membership.Z2.n_rows) * log( det(model.Sigma));
    PL += -.5 * accu(X_tilde % X_tilde);

    for(unsigned int k=0;k<net.adj.n_slices;k++)
        PL += -.5 * accu(
                    (mu_tilde.slice(k) % mu_tilde.slice(k))
                    %
                    (net.ZtOZ(membership.Z1, membership.Z2, false))
                    )
               + accu(
                    mu_tilde.slice(k)
                    %
                    (membership.Z1.t() * X_tilde.slice(k) * membership.Z2)
                    );

    return PL;
}










/* If you have defined m_step(SBM &, gaussian_multivariate &, gaussian_multivariate::network &)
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
// double PL(gaussian_multivariate & model,
//           SBM & membership,
//           gaussian_multivariate::network & net)





/* If you have defined m_step(SBM_sym &, gaussian_multivariate &, gaussian_multivariate::network &)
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
// double PL(gaussian_multivariate & model,
//           SBM_sym & membership,
//           gaussian_multivariate::network & net)





/* If you have defined m_step(LBM &, gaussian_multivariate &, gaussian_multivariate::network &)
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
// double PL(gaussian_multivariate & model,
//           LBM & membership,
//           gaussian_multivariate::network & net)





/* If one of the following specialization
 *     - m_step(LBM &, gaussian_multivariate &, gaussian_multivariate::network)
 *     - m_step(SBM &, gaussian_multivariate &, gaussian_multivariate::network)
 *     - m_step(SBM_sym &, gaussian_multivariate &, gaussian_multivariate::network)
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
// vec gaussian_multivariate::to_vector()
// {
// }





/* If m_step(SBM &, gaussian_multivariate &, gaussian_multivariate::network) is not defined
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

// gaussian_multivariate::gaussian_multivariate(SBM & membership, const vec & vectorized)
// {
// }





/* If m_step(SBM_sym &, gaussian_multivariate &, gaussian_multivariate::network) is not defined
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

// gaussian_multivariate::gaussian_multivariate(SBM_sym & membership, const vec & vectorized)
// {
// }





/* If m_step(LBM &, gaussian_multivariate &, gaussian_multivariate::network) is not defined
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

// gaussian_multivariate::gaussian_multivariate(LBM & membership, const vec & vectorized)
// {
// }





/* If one of the following specialization
 *     - m_step(LBM &, gaussian_multivariate &, gaussian_multivariate::network)
 *     - m_step(SBM &, gaussian_multivariate &, gaussian_multivariate::network)
 *     - m_step(SBM_sym &, gaussian_multivariate &, gaussian_multivariate::network)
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
 *
 * You can specialize this template in three function for SBM, LBM, and SBM_sym
 * if you need
 */

// template<class membership_type>
// inline
// double maximum_step_in_direction(membership_type & membership,
//                                  gaussian_multivariate & model,
//                                  gaussian_multivariate::network & net,
//                                  vec & direction)
// {
// }





/* If you have defined m_step(SBM &, gaussian_multivariate &, gaussian_multivariate::network &)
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
// vec grad(gaussian_multivariate & model,
//          SBM & membership,
//          gaussian_multivariate::network & net)
// {
// }





/* If you have defined m_step(SBM_sym &, gaussian_multivariate &, gaussian_multivariate::network &)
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
// vec grad(gaussian_multivariate & model,
//          SBM_sym & membership,
//          gaussian_multivariate::network & net)
// {
// }





/* If you have defined m_step(LBM &, gaussian_multivariate &, gaussian_multivariate::network &)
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
// vec grad(gaussian_multivariate & model,
//          LBM & membership,
//          gaussian_multivariate::network & net)
// {
// }





/* If one of the following specialization
 *     - grad(gaussian_multivariate &, LBM &, gaussian_multivariate::network)
 *     - grad(gaussian_multivariate &, SBM &, gaussian_multivariate::network)
 *     - grad(gaussian_multivariate &, SBM_sym &, gaussian_multivariate::network)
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
// vec grad_logf(gaussian_multivariate & model,
//               gaussian_multivariate::network & net,
//               unsigned int i,
//               unsigned int j,
//               unsigned int q,
//               unsigned int l)
// {
// }





/* If grad_logf(gaussian_multivariate &,
 *         gaussian_multivariate::network &,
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
// double grad_logf(gaussian_multivariate & model,
//                  gaussian_multivariate::network & net,
//                  unsigned int i,
//                  unsigned int j,
//                  unsigned int q,
//                  unsigned int l,
//                  unsigned int k)
// {
// }





/* If one of the following specialization
 *     - PL(gaussian_multivariate &, SBM &, gaussian_multivariate::network)
 *     - PL(gaussian_multivariate &, SBM_sym &, gaussian_multivariate::network)
 *     - PL(gaussian_multivariate &, LBM &, gaussian_multivariate::network)
 *   is Usefull and not definied
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * logf(i,j,q,l) see notations.
 */

// inline
// double logf(gaussian_multivariate & model,
//             gaussian_multivariate::network & net,
//             unsigned int i,
//             unsigned int j,
//             unsigned int q,
//             unsigned int l)
// {
// }
