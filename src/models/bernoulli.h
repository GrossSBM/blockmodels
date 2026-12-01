
class bernoulli
{
    public:

    class network : public scalar_network
    {
        public:
        network(Rcpp::List & network_from_R) : scalar_network(static_cast<SEXP>(network_from_R["adjacency"])) {}
    };

    /* parameters */
    unsigned int n_parameters;
    mat pi;

    scalar_products prod;

    bernoulli(SBM & membership, bernoulli::network & net)
    {
        n_parameters = membership.Z.n_cols * membership.Z.n_cols;
        pi.set_size(membership.Z.n_cols,membership.Z.n_cols);
    }
    
    bernoulli(SBM_sym & membership, bernoulli::network & net)
    {
        n_parameters = membership.Z.n_cols * (membership.Z.n_cols+1) / 2;
        pi.set_size(membership.Z.n_cols,membership.Z.n_cols);
    }
    
    bernoulli(LBM & membership, bernoulli::network & net)
    {
        n_parameters = membership.Z1.n_cols * membership.Z2.n_cols;
        pi.set_size(membership.Z1.n_cols,membership.Z2.n_cols);
    }

    inline
    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["pi"] = pi;
        values["n_parameters"] = n_parameters;

        return values;
    }
};

template <>
inline void e_fixed_step(SBM &membership, bernoulli &model, bernoulli::network &net, mat &lZ)
{
    model.prod.update_sbm(net, membership.Z);
    const scalar_products & p = model.prod;
    lZ += p.AZ * log(model.pi).t() + (p.MZ - p.AZ) * log(1 - model.pi).t()
        + p.AtZ * log(model.pi) + (p.MtZ - p.AtZ) * log(1 - model.pi);
}

template<>
inline
void e_fixed_step(SBM_sym & membership, bernoulli & model, bernoulli::network & net, mat & lZ)
{
    model.prod.update_sym(net, membership.Z);
    const scalar_products & p = model.prod;
    lZ += p.AZ * log(model.pi) + (p.MZ - p.AZ) * log(1 - model.pi);
}

template<>
inline
void e_fixed_step(LBM & membership, bernoulli & model, bernoulli::network & net, mat & lZ1, mat & lZ2)
{
    model.prod.update_lbm(net, membership.Z1, membership.Z2);
    const scalar_products & p = model.prod;
    lZ1 += p.AZ * log(model.pi).t() + (p.MZ - p.AZ) * log(1 - model.pi).t();
    lZ2 += p.AtZ * log(model.pi) + (p.MtZ - p.AtZ) * log(1 - model.pi);
}

// M step shared by SBM and SBM_sym
inline
double bernoulli_m_step_sbm(const mat & Z, bernoulli & model)
{
    mat ZtAZ = Z.t() * model.prod.AZ;
    mat ZtOZ = Z.t() * model.prod.MZ;

    model.pi = ZtAZ / ZtOZ;

    return
        (
            accu( (log(model.pi)-log(1-model.pi)) % ZtAZ )
            +
            accu( log(1-model.pi) % ZtOZ )
        );
}

template<>
inline
double m_step(SBM & membership, bernoulli & model, bernoulli::network & net)
{
    model.prod.update_sbm(net, membership.Z);
    return bernoulli_m_step_sbm(membership.Z, model);
}

template<>
inline
double m_step(SBM_sym & membership, bernoulli & model, bernoulli::network & net)
{
    model.prod.update_sym(net, membership.Z);
    return bernoulli_m_step_sbm(membership.Z, model)/2;
}

template<>
inline
double m_step(LBM & membership, bernoulli & model, bernoulli::network & net)
{
    model.prod.update_lbm(net, membership.Z1, membership.Z2);
    mat Z1tAZ2 = membership.Z1.t() * model.prod.AZ;
    mat Z1tMZ2 = membership.Z1.t() * model.prod.MZ;

    model.pi = Z1tAZ2 / Z1tMZ2;

    return
        (
            accu( log(model.pi) % Z1tAZ2 )
            +
            accu( log(1-model.pi) % (Z1tMZ2 - Z1tAZ2) )
        );
}
