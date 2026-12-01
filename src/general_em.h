

// struct for returning results of EM
template<class membership_type, class model_type>
struct result
{
    membership_type membership;
    model_type model;
    double PL;
    double H;
    
    template<class network_type>
    result(membership_type membership_init, network_type net) : 
        membership(membership_init),
        model(membership_init, net)
    {}

    Rcpp::List export_to_R()
    {
        Rcpp::List values;
        values["membership"] = membership.export_to_R();
        values["model"] = model.export_to_R();
        values["PL"] = PL;
        values["H"] = H;

        return values;
    }
};

// memberships as a vector, and back (projected on the simplex as in the E step)
inline vec membership_state(const SBM & m) { return vectorise(m.Z); }
inline vec membership_state(const LBM & m) { return join_cols(vectorise(m.Z1), vectorise(m.Z2)); }

inline void project_rows(mat & Z)
{
    double tol = TOL_P/Z.n_rows;
    boundaries(Z, tol, 1-tol);
    Z /= repmat( sum(Z,1), 1, Z.n_cols );
}

inline void set_membership_state(SBM & m, const vec & s)
{
    m.Z = reshape(s, m.Z.n_rows, m.Z.n_cols);
    project_rows(m.Z);
}

inline void set_membership_state(LBM & m, const vec & s)
{
    unsigned int n1 = m.Z1.n_elem;
    m.Z1 = reshape(s.subvec(0, n1-1), m.Z1.n_rows, m.Z1.n_cols);
    m.Z2 = reshape(s.subvec(n1, s.n_elem-1), m.Z2.n_rows, m.Z2.n_cols);
    project_rows(m.Z1);
    project_rows(m.Z2);
}

// M step of the memberships and of the model; J = H + PL
template<class membership_type, class model_type, class network_type>
inline
void em_m_step(result<membership_type,model_type> & res, network_type & net)
{
    res.H = res.membership.entropy();
    res.PL = res.membership.m_step();
    res.PL += m_step<membership_type,model_type>(res.membership, res.model, net);

    #ifdef DEBUG_EM
    fprintf(stderr,"J = %f\t H = %f\t PL = %f\n",res.H+res.PL,res.H,res.PL);
    #endif
}

// em
template<class membership_type, class model_type, class network_type, bool real_EM>
inline
result<membership_type,model_type> em(
            membership_type & membership_init,
            network_type & net
        )
{
    result<membership_type,model_type> res(membership_init,net);
    em_m_step(res, net);

    if(real_EM)
    {
        unsigned int em_iteration=0;
        double J = res.H + res.PL;
        double step_max = 1;
        // relative tolerance: J scales with the number of dyads
        auto going_on = [&](double gain) {
            return gain > TOL_EM * std::max(1.0, std::abs(J)) && em_iteration < EM_ITER_MAX;
        };

        // SQUAREM (Varadhan and Roland, 2008) on the memberships, kept if J does not decrease
        while(true)
        {
            vec s0 = membership_state(res.membership);
            res.membership.e_step(res.model, net);
            em_m_step(res, net);
            em_iteration++;
            double J1 = res.H + res.PL;
            double gain = J1 - J;
            J = J1;
            if(!going_on(gain)) break;
            if(!USE_SQUAREM) continue;

            vec s1 = membership_state(res.membership);
            res.membership.e_step(res.model, net);
            em_m_step(res, net);
            em_iteration++;
            gain = res.H + res.PL - J1;
            J = res.H + res.PL;
            if(!going_on(gain)) break;

            vec r = s1 - s0;
            vec v = membership_state(res.membership) - 2*s1 + s0;
            double alpha = std::min(norm(r) / norm(v), step_max);
            if(!std::isfinite(alpha)) continue;
            bool accepted = true;
            if(alpha > 1)
            {
                result<membership_type,model_type> candidate = res;
                set_membership_state(candidate.membership, s0 + 2*alpha*r + alpha*alpha*v);
                em_m_step(candidate, net);
                // stabilization step
                candidate.membership.e_step(candidate.model, net);
                em_m_step(candidate, net);
                em_iteration += 2;
                accepted = candidate.H + candidate.PL >= J;
                if(accepted)
                {
                    res = candidate;
                    J = res.H + res.PL;
                }
            }
            // step bound as in the SQUAREM package
            if(alpha == step_max)
                step_max = accepted ? 4 * step_max : std::max(1.0, step_max / 4);
        }

        #ifdef DEBUG_EM
        fprintf(stderr,"EM finised\n");
        #endif
    }

    return res;
}
