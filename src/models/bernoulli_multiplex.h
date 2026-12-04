/*
 * Multiplex binary network with dependent layers.
 *
 * The network has d layers on the same dyads. A dyad carries the combination
 * k in {0, ..., 2^d - 1} of its values over the layers (bit d-1-s for the
 * layer s) and, given the blocks q of i and l of j, P(k) = pi(k)(q,l).
 *
 * Missing values (NA), see notes/NA_dependent_multiplex.tex: the missingness
 * is assumed ignorable (MAR). A dyad carries a partial pattern p (the layers
 * observed on the dyad and their values) and contributes through its
 * marginal probability P(p) = sum of pi(k) over the full patterns k
 * compatible with p. A dyad observed on no layer does not contribute. The
 * M step has then no closed form: it is done by inner EM (minorize-maximize)
 * iterations, warm started from the pi of the previous M step.
 *
 * Without NA, the partial patterns are the full patterns, and the E and M
 * steps are the closed forms of the complete data.
 */

class bernoulli_multiplex
{
    public:

    class network
    {
        public:
        unsigned int n_layers;
        bool has_na;
        // The partial patterns p occurring in the data (on the dyads observed
        // on at least one layer), as bit masks (bit n_layers-1-s for the layer
        // s): obs(p) the observed layers, val(p) their values. Without NA, the
        // full patterns, in increasing order of k = val(p).
        uvec obs;
        uvec val;
        // indicator A^p of the dyads of partial pattern p, and its diagonal
        field<mat> adj_indicator;
        field<vec> indicator_diag;
        // presentZD(p) is false when the pattern p only occurs on the diagonal,
        // which is not used by SBM and SBM_sym: it is then skipped
        uvec presentZD;
        // the full patterns k compatible with p
        field<uvec> compatible;

        network(Rcpp::List & network_from_R)
        {
            Rcpp::List adj_list = network_from_R["adjacency"];
            n_layers = adj_list.size();
            std::vector<mat> adj(n_layers);
            for(unsigned int s=0; s<n_layers; s++)
                adj[s] = Rcpp::as<mat>(adj_list[s]);

            unsigned int n_rows = adj[0].n_rows, n_cols = adj[0].n_cols;
            uword N = (uword) n_rows * n_cols;
            uword K = (1U << n_layers);
            uword all_layers = K - 1;

            // partial pattern of each dyad, coded obs * K + val (K * K: no layer observed)
            const uword none = K * K;
            std::vector<uword> code(N);
            std::map<uword, uword> index; // code -> p (ordered by code)
            has_na = false;
            for(uword e=0; e<N; e++)
            {
                uword o = 0, v = 0;
                for(unsigned int s=0; s<n_layers; s++)
                {
                    double x = adj[s](e);
                    if(!std::isfinite(x)) continue;
                    uword bit = 1U << (n_layers-1-s);
                    o |= bit;
                    if(x != 0) v |= bit;
                }
                if(o != all_layers) has_na = true;
                code[e] = (o == 0) ? none : o * K + v;
                if(o != 0) index[code[e]] = 0;
            }
            if(index.empty())
                Rcpp::stop("No valid edges in adjacency matrices. They are all NAs.");

            uword n_patterns = 0;
            for(auto & it : index) it.second = n_patterns++;

            obs.set_size(n_patterns);
            val.set_size(n_patterns);
            adj_indicator.set_size(n_patterns);
            indicator_diag.set_size(n_patterns);
            presentZD.set_size(n_patterns);
            compatible.set_size(n_patterns);
            for(auto & it : index)
            {
                uword p = it.second;
                obs(p) = it.first / K;
                val(p) = it.first % K;
                adj_indicator(p).zeros(n_rows, n_cols);
                std::vector<uword> c;
                for(uword k=0; k<K; k++)
                    if((k & obs(p)) == val(p))
                        c.push_back(k);
                compatible(p) = conv_to<uvec>::from(c);
            }
            for(uword e=0; e<N; e++)
                if(code[e] != none)
                    adj_indicator(index[code[e]])(e) = 1;
            for(uword p=0; p<n_patterns; p++)
            {
                indicator_diag(p) = adj_indicator(p).diag();
                presentZD(p) = accu(adj_indicator(p)) - accu(indicator_diag(p)) > 0 ? 1 : 0;
            }
        }

        // A^p Z, or A^p' Z if t (zd: diagonal excluded)
        mat IZ(unsigned int p, const mat & Z, bool zd, bool t) const
        {
            mat out = t ? mat(adj_indicator(p).t() * Z) : mat(adj_indicator(p) * Z);
            if(zd) out -= Z.each_col() % indicator_diag(p);
            return out;
        }
    };

    // parameters
    unsigned int n_parameters;

    // pi(k)(q,l): probability of the combination k of values over the layers
    // in the block pair (q,l)
    field<mat> pi;

    unsigned int d; //pour avoir le nombre de reseaux

    // true once pi has been set by an M step (warm start of the inner
    // iterations of the M step with missing values)
    bool fitted;

    bernoulli_multiplex(SBM & membership, bernoulli_multiplex::network & net)
    {
         n_parameters =((1U << net.n_layers)-1) * membership.Z.n_cols * membership.Z.n_cols;
         pi.set_size(1U << net.n_layers);
         d=net.n_layers;
         fitted=false;
         for (unsigned int k=0; k<pi.n_elem;k++)
             pi(k).set_size(membership.Z.n_cols,membership.Z.n_cols);
    }

    bernoulli_multiplex(SBM_sym & membership, bernoulli_multiplex::network & net)
    {
         n_parameters = ((1U << net.n_layers)-1) * membership.Z.n_cols*(membership.Z.n_cols+1)/2;
         pi.set_size(1U << net.n_layers);
         d=net.n_layers;
         fitted=false;
         for (unsigned int k=0; k<pi.n_elem;k++)
             pi(k).set_size(membership.Z.n_cols,membership.Z.n_cols);
    }

    bernoulli_multiplex(LBM & membership, bernoulli_multiplex::network & net)
    {
         n_parameters = ((1U << net.n_layers)-1) * membership.Z1.n_cols*membership.Z2.n_cols;
         pi.set_size(1U << net.n_layers);
         d=net.n_layers;
         fitted=false;
         for (unsigned int k=0; k<pi.n_elem;k++)
             pi(k).set_size(membership.Z1.n_cols,membership.Z2.n_cols);
    }

    inline
    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["n_parameters"] = n_parameters;

        Rcpp::List pi_as_list;

        for(unsigned int k=0;k<pi.n_elem;k++)
        {
                char name[64];
                for(unsigned int t=0; t<64; name[t++]=0);
                for (unsigned int s=0;s<d;s++)
                {
                    if  ((k>> (d-1-s)) & 1U )
                        name[s]='1';
                    else
                        name[s]='0';
                }

            pi_as_list[name]=pi(k);
        }
        values["pi"] = pi_as_list;

        return values;
    }

    /* Keep this. When this is not usefull, this is not used. */
    inline vec to_vector();
    bernoulli_multiplex(SBM &, const vec &);
    bernoulli_multiplex(SBM_sym &, const vec &);
    bernoulli_multiplex(LBM &, const vec &);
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



/* P(p)(q,l): marginal probability of the partial pattern p in the block pair
 * (q,l), sum of pi(k) over the full patterns k compatible with p (pi(k) itself
 * for a full pattern k) */
inline
mat bm_P(const bernoulli_multiplex & model,
         const bernoulli_multiplex::network & net,
         uword p)
{
    const uvec & c = net.compatible(p);
    mat P = model.pi(c(0));
    for(uword i=1; i<c.n_elem; i++)
        P += model.pi(c(i));
    return P;
}



/* M step, from the expected numbers Np(p) of dyads of partial pattern p in the
 * block pairs, for the patterns p used (used(p) != 0), and their sum N.
 * Returns PL = sum_p < Np(p), log P(p) > at the new pi.
 *
 * Without NA: pi(k) = N^k / N.
 *
 * With NA (notes, eq. MM): the count of a partial pattern p is shared among
 * its compatible full patterns proportionally to their current probabilities,
 *     pi(k) <- pi(k) / N * sum_{p : k compatible with p} Np(p) / P(p),
 * iterated to convergence. Each iteration increases PL, which is concave in pi:
 * the iterations converge to its maximum. A pattern k compatible with no used
 * pattern p gets pi(k) = 0. */
inline
double bm_m_step(bernoulli_multiplex & model,
                 const bernoulli_multiplex::network & net,
                 const field<mat> & Np,
                 const uvec & used,
                 const mat & N)
{
    unsigned int K = model.pi.n_elem;
    double PL = 0;
    bool warm = model.fitted;
    model.fitted = true;

    if(!net.has_na)
    {
        for(unsigned int k=0; k<K; k++)
            model.pi(k).zeros(size(N));
        for(uword p=0; p<Np.n_elem; p++)
        {
            if(!used(p)) continue;
            unsigned int k = net.val(p);
            model.pi(k) = Np(p) / N;
            PL += accu(Np(p) % log(model.pi(k)));
        }
        return PL;
    }

    // first iteration from the uniform distribution
    auto uniform_start = [&]() {
        for(unsigned int k=0; k<K; k++)
            model.pi(k).zeros(size(N));
        for(uword p=0; p<Np.n_elem; p++)
        {
            if(!used(p)) continue;
            const uvec & c = net.compatible(p);
            mat share = Np(p) / c.n_elem;
            for(uword i=0; i<c.n_elem; i++)
                model.pi(c(i)) += share;
        }
        for(unsigned int k=0; k<K; k++)
            model.pi(k) /= N;
    };

    field<mat> P(Np.n_elem);
    auto objective = [&]() {
        double F = 0;
        for(uword p=0; p<Np.n_elem; p++)
        {
            if(!used(p)) continue;
            P(p) = bm_P(model, net, p);
            F += accu(Np(p) % log(P(p)));
        }
        return F;
    };

    // warm start from the previous pi (positive on the patterns compatible
    // with the used ones), unless it is not usable
    if(!warm)
        uniform_start();
    PL = objective();
    if(!std::isfinite(PL))
    {
        uniform_start();
        PL = objective();
    }

    field<mat> R(K);
    for(unsigned int it=0; it<INNER_EM_ITER_MAX; it++)
    {
        for(unsigned int k=0; k<K; k++)
            R(k).zeros(size(N));
        for(uword p=0; p<Np.n_elem; p++)
        {
            if(!used(p)) continue;
            const uvec & c = net.compatible(p);
            mat r = Np(p) / P(p);
            for(uword i=0; i<c.n_elem; i++)
                R(c(i)) += r;
        }
        for(unsigned int k=0; k<K; k++)
            model.pi(k) = model.pi(k) % R(k) / N;

        double PL_new = objective();
        double gain = PL_new - PL;
        PL = PL_new;
        if(gain <= TOL_INNER_EM * std::max(1.0, std::abs(PL)))
            break;
    }

    return PL;
}





/* E step
 *
 * forall i,q ; lZ_{iq} += \sum_{jl} Z_{jl} (logf(i,j,q,l) + logf(j,i,l,q))
 * with logf(i,j,q,l) = log P(p_ij)(q,l), p_ij the partial pattern of (i,j)
 */

template<>
inline
void e_fixed_step(SBM & membership,
                  bernoulli_multiplex & model,
                  bernoulli_multiplex::network & net,
                  mat & lZ)
{
        for(unsigned int p=0;p<net.adj_indicator.n_elem;p++)
        {
           if (!net.presentZD(p)) continue;
           mat lP = log(bm_P(model, net, p));
           lZ+=net.IZ(p, membership.Z, true, false) * lP.t()
              + net.IZ(p, membership.Z, true, true) * lP;
        }

}



/* forall i,q ; lZ_{iq} += \sum_{jl} Z_{jl} logf(i,j,q,l) */

template<>
inline
void e_fixed_step(SBM_sym & membership,
                   bernoulli_multiplex & model,
                   bernoulli_multiplex::network & net,
                   mat & lZ)
{

        for(unsigned int p=0;p<net.adj_indicator.n_elem;p++)
        {
           if (!net.presentZD(p)) continue;
           lZ+=net.IZ(p, membership.Z, true, false) * log(bm_P(model, net, p).t());
        }

}



/* forall i,q ; lZ1_{iq} += \sum_{jl} Z2_{jl} logf(i,j,q,l)
 * forall j,l ; lZ2_{jl} += \sum_{iq} Z1_{iq} logf(i,j,q,l)
 */

template<>
inline
void e_fixed_step(LBM & membership,
                   bernoulli_multiplex & model,
                   bernoulli_multiplex::network & net,
                   mat & lZ1,
                   mat & lZ2)
{
        for(unsigned int p=0;p<net.adj_indicator.n_elem;p++)
        {
           mat lP = log(bm_P(model, net, p));
           lZ1+=net.IZ(p, membership.Z2, false, false) * lP.t();
           lZ2+=net.IZ(p, membership.Z1, false, true) * lP;
        }

}



/* M step: returns PL at the maximum (with NA, at the end of the inner
 * iterations) */

template<>
inline
double m_step(SBM & membership,
               bernoulli_multiplex & model,
               bernoulli_multiplex::network & net)
{
        field<mat> Np(net.adj_indicator.n_elem);
        for(unsigned int p=0;p<net.adj_indicator.n_elem;p++)
        {
               if (!net.presentZD(p)) continue;
               Np(p) = membership.Z.t() * net.IZ(p, membership.Z, true, false);
        }

        mat N;
        if(net.has_na)
        {
            // expected number of dyads observed on at least one layer
            N.zeros(membership.Z.n_cols, membership.Z.n_cols);
            for(unsigned int p=0;p<Np.n_elem;p++)
                if (net.presentZD(p)) N += Np(p);
        }
        else
            N = sum(membership.Z,0).t() * sum(membership.Z,0) - membership.Z.t() * membership.Z; // Z' M Z, M without diagonal

        return bm_m_step(model, net, Np, net.presentZD, N);
}



template<>
inline
double m_step(SBM_sym & membership,
               bernoulli_multiplex & model,
               bernoulli_multiplex::network & net)
{

       return m_step<SBM>(membership,model,net)/2;

}



template<>
inline
double m_step(LBM & membership,
               bernoulli_multiplex & model,
               bernoulli_multiplex::network & net)
{
        field<mat> Np(net.adj_indicator.n_elem);
        for(unsigned int p=0;p<net.adj_indicator.n_elem;p++)
               Np(p) = membership.Z1.t() * net.adj_indicator(p) * membership.Z2;

        mat N;
        if(net.has_na)
        {
            N.zeros(membership.Z1.n_cols, membership.Z2.n_cols);
            for(unsigned int p=0;p<Np.n_elem;p++)
                N += Np(p);
        }
        else
            N = sum(membership.Z1,0).t() * sum(membership.Z2,0); // Z1' 1 Z2

        return bm_m_step(model, net, Np, ones<uvec>(Np.n_elem), N);
}





/* If you have defined m_step(SBM &, bernoulli_multiplex &, bernoulli_multiplex::network &)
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
// double PL(bernoulli_multiplex & model,
//           SBM & membership,
//           bernoulli_multiplex::network & net)





/* If you have defined m_step(SBM_sym &, bernoulli_multiplex &, bernoulli_multiplex::network &)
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
// double PL(bernoulli_multiplex & model,
//           SBM_sym & membership,
//           bernoulli_multiplex::network & net)





/* If you have defined m_step(LBM &, bernoulli_multiplex &, bernoulli_multiplex::network &)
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
// double PL(bernoulli_multiplex & model,
//           LBM & membership,
//           bernoulli_multiplex::network & net)





/* If one of the following specialization
 *     - m_step(LBM &, bernoulli_multiplex &, bernoulli_multiplex::network)
 *     - m_step(SBM &, bernoulli_multiplex &, bernoulli_multiplex::network)
 *     - m_step(SBM_sym &, bernoulli_multiplex &, bernoulli_multiplex::network)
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
// vec bernoulli_multiplex::to_vector()
// {
// }





/* If m_step(SBM &, bernoulli_multiplex &, bernoulli_multiplex::network) is not defined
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

// bernoulli_multiplex::bernoulli_multiplex(SBM & membership, const vec & vectorized)
// {
// }





/* If m_step(SBM_sym &, bernoulli_multiplex &, bernoulli_multiplex::network) is not defined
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

// bernoulli_multiplex::bernoulli_multiplex(SBM_sym & membership, const vec & vectorized)
// {
// }





/* If m_step(LBM &, bernoulli_multiplex &, bernoulli_multiplex::network) is not defined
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

// bernoulli_multiplex::bernoulli_multiplex(LBM & membership, const vec & vectorized)
// {
// }





/* If one of the following specialization
 *     - m_step(LBM &, bernoulli_multiplex &, bernoulli_multiplex::network)
 *     - m_step(SBM &, bernoulli_multiplex &, bernoulli_multiplex::network)
 *     - m_step(SBM_sym &, bernoulli_multiplex &, bernoulli_multiplex::network)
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
//                                  bernoulli_multiplex & model,
//                                  bernoulli_multiplex::network & net,
//                                  vec & direction)
// {
// }





/* If you have defined m_step(SBM &, bernoulli_multiplex &, bernoulli_multiplex::network &)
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
// vec grad(bernoulli_multiplex & model,
//          SBM & membership,
//          bernoulli_multiplex::network & net)
// {
// }





/* If you have defined m_step(SBM_sym &, bernoulli_multiplex &, bernoulli_multiplex::network &)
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
// vec grad(bernoulli_multiplex & model,
//          SBM_sym & membership,
//          bernoulli_multiplex::network & net)
// {
// }





/* If you have defined m_step(LBM &, bernoulli_multiplex &, bernoulli_multiplex::network &)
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
// vec grad(bernoulli_multiplex & model,
//          LBM & membership,
//          bernoulli_multiplex::network & net)
// {
// }





/* If one of the following specialization
 *     - grad(bernoulli_multiplex &, LBM &, bernoulli_multiplex::network)
 *     - grad(bernoulli_multiplex &, SBM &, bernoulli_multiplex::network)
 *     - grad(bernoulli_multiplex &, SBM_sym &, bernoulli_multiplex::network)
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
// vec grad_logf(bernoulli_multiplex & model,
//               bernoulli_multiplex::network & net,
//               unsigned int i,
//               unsigned int j,
//               unsigned int q,
//               unsigned int l)
// {
// }





/* If grad_logf(bernoulli_multiplex &,
 *         bernoulli_multiplex::network &,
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
// double grad_logf(bernoulli_multiplex & model,
//                  bernoulli_multiplex::network & net,
//                  unsigned int i,
//                  unsigned int j,
//                  unsigned int q,
//                  unsigned int l,
//                  unsigned int k)
// {
// }





/* If one of the following specialization
 *     - PL(bernoulli_multiplex &, SBM &, bernoulli_multiplex::network)
 *     - PL(bernoulli_multiplex &, SBM_sym &, bernoulli_multiplex::network)
 *     - PL(bernoulli_multiplex &, LBM &, bernoulli_multiplex::network)
 *   is Usefull and not definied
 * Then
 *     Usefull, Mandatory
 * Else
 *     Useless
 *
 * logf(i,j,q,l) see notations.
 */

// inline
// double logf(bernoulli_multiplex & model,
//             bernoulli_multiplex::network & net,
//             unsigned int i,
//             unsigned int j,
//             unsigned int q,
//             unsigned int l)
// {
// }
