
class poisson
{
    public:

    class network : public scalar_network
    {
        public:
        // precalculated value for liklihood
        double accu_log_fact_XZD;
        double accu_log_fact_X;

        network(Rcpp::List & network_from_R) : scalar_network(static_cast<SEXP>(network_from_R["adjacency"]), true)
        {
            accu_log_fact_X = sum_log_fact;
            accu_log_fact_XZD = sum_log_fact - sum_log_fact_diag;
        }
    };

    /* parameters */
    unsigned int n_parameters;
    mat lambda;

    scalar_products prod;

    poisson(SBM & membership, poisson::network & net)
    {
        n_parameters = membership.Z.n_cols * membership.Z.n_cols;
        lambda.set_size(membership.Z.n_cols,membership.Z.n_cols);
    }
    
    poisson(SBM_sym & membership, poisson::network & net)
    {
        n_parameters = membership.Z.n_cols * (membership.Z.n_cols+1)/2;
        lambda.set_size(membership.Z.n_cols,membership.Z.n_cols);
    }
    
    poisson(LBM & membership, poisson::network & net)
    {
        n_parameters = membership.Z1.n_cols * membership.Z2.n_cols;
        lambda.set_size(membership.Z1.n_cols,membership.Z2.n_cols);
    }

    inline
    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["lambda"] = lambda;
        values["n_parameters"] = n_parameters;

        return values;
    }
};

template<>
inline
void e_fixed_step(SBM & membership, poisson & model, poisson::network & net, mat & lZ)
{
    model.prod.update_sbm(net, membership.Z);
    const scalar_products & p = model.prod;
    lZ+= p.AZ * log(model.lambda).t()
       - p.MZ * model.lambda.t()
       + p.AtZ * log(model.lambda)
       - p.MtZ * model.lambda;
}

template<>
inline
void e_fixed_step(SBM_sym & membership, poisson & model, poisson::network & net, mat & lZ)
{
    model.prod.update_sym(net, membership.Z);
    const scalar_products & p = model.prod;
    lZ+= p.AZ * log(model.lambda).t()
       - p.MZ * model.lambda.t();
}

template<>
inline
void e_fixed_step(LBM & membership, poisson & model, poisson::network & net, mat & lZ1, mat & lZ2)
{
    model.prod.update_lbm(net, membership.Z1, membership.Z2);
    const scalar_products & p = model.prod;
    lZ1 += p.AZ * log(model.lambda).t()
         - p.MZ * model.lambda.t();
    lZ2 += p.AtZ * log(model.lambda)
         - p.MtZ * model.lambda;
}

// M step shared by SBM, SBM_sym and LBM
inline
double poisson_m_step(const mat & Zr, poisson & model, double accu_log_fact)
{
    mat ZtAZ = Zr.t() * model.prod.AZ;
    mat ZtMZ = Zr.t() * model.prod.MZ;
    model.lambda = ZtAZ / ZtMZ;

    return
        (
            accu( - (model.lambda % ZtMZ) + (log(model.lambda) % ZtAZ) )
            - accu_log_fact
        );
}

template<>
inline
double m_step(SBM & membership, poisson & model, poisson::network & net)
{
    model.prod.update_sbm(net, membership.Z);
    return poisson_m_step(membership.Z, model, net.accu_log_fact_XZD);
}

template<>
inline
double m_step(SBM_sym & membership, poisson & model, poisson::network & net)
{
    model.prod.update_sym(net, membership.Z);
    return poisson_m_step(membership.Z, model, net.accu_log_fact_XZD)/2;
}

template<>
inline
double m_step(LBM & membership, poisson & model, poisson::network & net)
{
    model.prod.update_lbm(net, membership.Z1, membership.Z2);
    return poisson_m_step(membership.Z1, model, net.accu_log_fact_X);
}
