// Network with K layers (no missing values): the layers and their diagonals; the products
// without diagonal, or with the matrix of ones, are computed without storing these matrices
struct multivariate_network
{
    cube adj;
    mat adj_diag; // column k: diagonal of layer k

    multivariate_network(Rcpp::List & network_from_R)
    {
        Rcpp::List adj_list = network_from_R["adjacency"];
        mat first_mat = Rcpp::as<mat>( adj_list[0] );
        adj.set_size(first_mat.n_rows, first_mat.n_cols, adj_list.size());
        adj_diag.set_size(std::min(first_mat.n_rows, first_mat.n_cols), adj_list.size());
        for(int k=0; k<adj_list.size(); k++)
        {
            adj.slice(k) = Rcpp::as<mat>(adj_list[k]);
            adj_diag.col(k) = adj.slice(k).diag();
        }
    }

    // A_k Z, or A_k' Z if t (zd: diagonal excluded)
    mat AkZ(unsigned int k, const mat & Z, bool zd, bool t) const
    {
        mat out = t ? mat(adj.slice(k).t() * Z) : mat(adj.slice(k) * Z);
        if(zd) out -= Z.each_col() % adj_diag.col(k);
        return out;
    }

    // 1 Z with n_out rows (zd: diagonal excluded)
    static mat onesZ(const mat & Z, unsigned int n_out, bool zd)
    {
        mat out = repmat(sum(Z, 0), n_out, 1);
        if(zd) out -= Z;
        return out;
    }

    // Za' 1 Zb (zd: diagonal excluded)
    static mat ZtOZ(const mat & Za, const mat & Zb, bool zd)
    {
        mat out = sum(Za, 0).t() * sum(Zb, 0);
        if(zd) out -= Za.t() * Zb;
        return out;
    }

    // sum of the squares of layer k (zd: diagonal excluded)
    double sum_squares(unsigned int k, bool zd) const
    {
        return accu(adj.slice(k) % adj.slice(k)) - (zd ? accu(adj_diag.col(k) % adj_diag.col(k)) : 0);
    }
};

// iL applied on the tubes of the layers, diagonal set to 0
inline cube whiten_zd(mat & iL, multivariate_network & net)
{
    cube X = apply_matrix_on_tubes(iL, net.adj);
    for(unsigned int k=0; k<X.n_slices; k++)
        X.slice(k).diag().zeros();
    return X;
}
