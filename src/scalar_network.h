// Scalar network: adjacency (NA set to 0, sparse below SPARSE_DENSITY), mask only if NA
struct scalar_network
{
    bool sparse;
    mat adj;         // when !sparse
    sp_mat adj_sp;   // when sparse
    vec adj_diag;
    bool has_na;
    mat mask;        // only when has_na
    vec mask_diag;   // only when has_na

    double nb_obs;   // observed entries
    double nb_obsZD; // observed entries off the diagonal

    double sum_square, sum_squareZD;     // sum of A^2 (ZD: off the diagonal)
    double sum_log_fact, sum_log_factZD; // sum of log(A!), if with_log_fact

    scalar_network(SEXP adjacency, bool with_log_fact = false, bool allow_sparse = true)
    {
        Rcpp::NumericMatrix A(adjacency);
        unsigned int n_rows = A.nrow(), n_cols = A.ncol();
        uword N = (uword) n_rows * n_cols;
        const double * x = A.begin();

        uword n_missing = 0, n_nonzero = 0;
        double square_diag = 0, log_fact_diag = 0;
        sum_square = sum_log_fact = 0;
        for(uword e = 0; e < N; e++)
        {
            if(!std::isfinite(x[e])) { n_missing++; continue; }
            if(x[e] == 0) continue;
            n_nonzero++;
            bool diag = e % n_rows == e / n_rows;
            sum_square += x[e] * x[e];
            if(diag) square_diag += x[e] * x[e];
            if(!with_log_fact) continue;
            double v = 0;
            for(unsigned int k = 2; k <= x[e]; k++)
                v += log(static_cast<double>(k));
            sum_log_fact += v;
            if(diag) log_fact_diag += v;
        }
        sum_squareZD = sum_square - square_diag;
        sum_log_factZD = sum_log_fact - log_fact_diag;
        has_na = n_missing > 0;
        if(n_missing == N)
            Rcpp::stop("No valid edges in adjacency matrix. They are all NAs.");

        sparse = allow_sparse && n_nonzero < SPARSE_DENSITY * N;
        if(sparse)
        {
            umat locations(2, n_nonzero);
            vec values(n_nonzero);
            uword p = 0;
            for(uword e = 0; e < N; e++)
                if(std::isfinite(x[e]) && x[e] != 0)
                {
                    locations(0, p) = e % n_rows;
                    locations(1, p) = e / n_rows;
                    values(p++) = x[e];
                }
            adj_sp = sp_mat(locations, values, n_rows, n_cols);
            adj_diag = vec(adj_sp.diag());
        }
        else
        {
            adj = mat(x, n_rows, n_cols);
            adj.elem(find_nonfinite(adj)).zeros();
            adj_diag = adj.diag();
        }
        if(has_na)
        {
            mask.ones(n_rows, n_cols);
            for(uword e = 0; e < N; e++)
                if(!std::isfinite(x[e])) mask(e) = 0;
            mask_diag = mask.diag();
        }
        nb_obs = has_na ? accu(mask) : N;
        nb_obsZD = nb_obs - (has_na ? accu(mask_diag) : adj_diag.n_elem);
    }

    unsigned int n_rows() const { return sparse ? adj_sp.n_rows : adj.n_rows; }
    unsigned int n_cols() const { return sparse ? adj_sp.n_cols : adj.n_cols; }

    // rows of Z scaled by d
    static mat scale_rows(const vec & d, const mat & Z)
    {
        return Z.each_col() % d;
    }

    // A Z, or A' Z if t (zd: diagonal excluded)
    mat AZ(const mat & Z, bool zd, bool t) const
    {
        mat out;
        if(sparse) out = t ? mat((Z.t() * adj_sp).t()) : mat(adj_sp * Z);
        else out = t ? mat(adj.t() * Z) : mat(adj * Z);
        if(zd) out -= scale_rows(adj_diag, Z);
        return out;
    }

    // M Z, or M' Z if t, M the observation mask (zd: diagonal excluded)
    mat MZ(const mat & Z, bool zd, bool t) const
    {
        if(!has_na)
        {
            mat out = repmat(sum(Z, 0), t ? n_cols() : n_rows(), 1);
            if(zd) out -= Z;
            return out;
        }
        mat out = t ? mat(mask.t() * Z) : mat(mask * Z);
        if(zd) out -= scale_rows(mask_diag, Z);
        return out;
    }

    // Za' M Zb (zd: diagonal excluded)
    mat ZtMZ(const mat & Za, const mat & Zb, bool zd) const
    {
        return Za.t() * MZ(Zb, zd, false);
    }

    // X o M, diagonal set to 0 if zd
    void mask_out(mat & X, bool zd) const
    {
        if(has_na) X %= mask;
        if(zd) X.diag().zeros();
    }
};

// A Zc, M Zc, A' Zr, M' Zr, recomputed only when the memberships change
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
        AZ = net.AZ(Zc, zd, false);
        MZ = net.MZ(Zc, zd, false);
        if(with_transposed)
        {
            AtZ = net.AZ(Zr, zd, true);
            MtZ = net.MZ(Zr, zd, true);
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
