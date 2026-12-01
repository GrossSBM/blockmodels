// Scalar network: adjacency (NA set to 0), and the observation mask only when there are NA
struct scalar_network
{
    mat adj;
    vec adj_diag;
    bool has_na;
    mat mask;        // only when has_na
    vec mask_diag;   // only when has_na

    double nb_obs;   // observed entries
    double nb_obsZD; // observed entries off the diagonal

    scalar_network(SEXP adjacency)
    {
        Rcpp::NumericMatrix A(adjacency);
        adj = mat(A.begin(), A.nrow(), A.ncol());
        uvec missing = find_nonfinite(adj);
        has_na = missing.n_elem > 0;
        if(has_na)
        {
            if(missing.n_elem == adj.n_elem)
                Rcpp::stop("No valid edges in adjacency matrix. They are all NAs.");
            adj.elem(missing).zeros();
            mask.ones(adj.n_rows, adj.n_cols);
            mask.elem(missing).zeros();
            mask_diag = mask.diag();
        }
        adj_diag = adj.diag();
        nb_obs = has_na ? accu(mask) : adj.n_elem;
        nb_obsZD = nb_obs - (has_na ? accu(mask_diag) : adj_diag.n_elem);
    }

    // rows of Z scaled by d
    static mat scale_rows(const vec & d, const mat & Z)
    {
        return Z.each_col() % d;
    }

    // A Z, A' Z (zd: diagonal of A excluded)
    mat AZ(const mat & Z, bool zd) const
    {
        mat out = adj * Z;
        if(zd) out -= scale_rows(adj_diag, Z);
        return out;
    }
    mat AtZ(const mat & Z, bool zd) const
    {
        mat out = adj.t() * Z;
        if(zd) out -= scale_rows(adj_diag, Z);
        return out;
    }

    // M Z, M' Z, M the observation mask (zd: diagonal excluded)
    mat MZ(const mat & Z, bool zd, unsigned int n_rows) const
    {
        if(has_na)
        {
            mat out = mask * Z;
            if(zd) out -= scale_rows(mask_diag, Z);
            return out;
        }
        mat out = repmat(sum(Z, 0), n_rows, 1);
        if(zd) out -= Z;
        return out;
    }
    mat MtZ(const mat & Z, bool zd, unsigned int n_rows) const
    {
        if(has_na)
        {
            mat out = mask.t() * Z;
            if(zd) out -= scale_rows(mask_diag, Z);
            return out;
        }
        mat out = repmat(sum(Z, 0), n_rows, 1);
        if(zd) out -= Z;
        return out;
    }
};

// A Zc, M Zc, A' Zr, M' Zr, recomputed only when the memberships change (M step, next E step)
struct scalar_products
{
    mat Zr, Zc;
    mat AZ, MZ, AtZ, MtZ;
    bool transposed{false};

    void update(const scalar_network & net, const mat & Z_rows, const mat & Z_cols,
                bool zd, bool with_transposed)
    {
        bool same = Zr.n_elem > 0 && transposed == with_transposed
                    && size(Zr) == size(Z_rows) && size(Zc) == size(Z_cols)
                    && std::equal(Zr.begin(), Zr.end(), Z_rows.begin())
                    && std::equal(Zc.begin(), Zc.end(), Z_cols.begin());
        if(same) return;
        Zr = Z_rows;
        Zc = Z_cols;
        transposed = with_transposed;
        AZ = net.AZ(Zc, zd);
        MZ = net.MZ(Zc, zd, net.adj.n_rows);
        if(with_transposed)
        {
            AtZ = net.AtZ(Zr, zd);
            MtZ = net.MtZ(Zr, zd, net.adj.n_cols);
        }
    }

    // SBM_sym: A' Z = A Z
    void update_sym(const scalar_network & net, const mat & Z)
    {
        update(net, Z, Z, true, false);
    }
    void update_sbm(const scalar_network & net, const mat & Z)
    {
        update(net, Z, Z, true, true);
    }
    void update_lbm(const scalar_network & net, const mat & Z1, const mat & Z2)
    {
        update(net, Z1, Z2, false, true);
    }
};
