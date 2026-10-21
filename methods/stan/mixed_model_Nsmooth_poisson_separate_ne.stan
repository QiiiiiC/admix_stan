// mixed_model_Nsmooth_poisson_separate_ne.stan: IBD segment counts (Poisson) and SNP covariance (multivariate Student-t), as independent; two log-Ne random walks, one for the IBD term and one for the SNP term.
// The likelihood is in branch.stanfunctions (included below).
functions {
#include branch.stanfunctions
}

data {
    // ---- Topology (methods/stan_data.py) ----
    int<lower=1> n_leaves;
    int<lower=1> n_nodes;                                          // branches; parents have higher indices
    int<lower=1> n_events;
    int<lower=0> n_admixture;
    array[n_events] int<lower=0, upper=n_admixture> event_admix;   // admixture index; 0 = merge
    array[n_events, 3] int<lower=1, upper=n_nodes> event_nodes;    // merge: child, child, parent
                                                                   // admixture: child, source (f), source (1 - f)
    array[n_events] int<lower=0, upper=2> n_pred;                  // events this one must come after
    array[n_events, 2] int<lower=0, upper=n_events> pred;
    array[n_events] int<lower=0, upper=n_nodes> n_open;            // other branches open when it is processed
    array[n_events, n_nodes] int<lower=0, upper=n_nodes> open;
    array[n_admixture] int<lower=1, upper=n_events> admix_event;
    array[n_nodes] int<lower=0, upper=n_events> start_event;       // creating event; 0 = leaf
    array[n_nodes] int<lower=0, upper=n_events> end_event;         // consuming event; 0 = root
    int<lower=1, upper=n_nodes> root;
    array[n_nodes] int<lower=0, upper=n_nodes> ne_parent;          // branch it flows into; 0 = root / admixed
    array[n_nodes] int<lower=0, upper=n_admixture> ne_admix_idx;   // admixture index if the branch is admixed
    // ---- IBD ----
    array[n_leaves] int<lower=0> n_samples;                        // haploid samples per leaf
    int<lower=1> n_bins;
    array[n_bins, 2] real<lower=0> bin_length;                     // [u, v) cM
    real<lower=0> T_max;                                           // length of the root branch
    real<lower=0> cm;                                              // genome length
    array[n_bins, n_leaves, n_leaves] int<lower=0> ibd_count;
    // ---- SNP ----
    matrix[n_leaves, n_leaves] w_hat;
    cov_matrix[(n_leaves * (n_leaves - 1)) %/% 2] w_cov;          // jackknife covariance of w_hat's entries i < j
    int<lower=(n_leaves * (n_leaves - 1)) %/% 2 + 1> w_blocks;    // jackknife blocks behind w_cov
}

transformed data {
    int n_pairs = (n_leaves * (n_leaves + 1)) %/% 2;
    array[n_pairs] int pair_i = pair_first(n_leaves);
    array[n_pairs] int pair_j = pair_second(n_leaves);
    int n_edges = count_edges(bin_length);
    vector[n_edges] edges = bin_edges(bin_length, n_edges);
    array[n_bins] int lo = edge_index(bin_length, edges, 1);
    array[n_bins] int hi = edge_index(bin_length, edges, 2);
    vector[n_edges] u50 = edges / 50.0;                            // recombination per generation
    vector[n_edges] root_tail = exp(-u50 * T_max);
    vector[n_bins * n_pairs] exposure = pair_exposure(n_samples, cm, n_bins, pair_i, pair_j);
    array[n_bins * n_pairs] int count_flat = flat_counts(ibd_count, pair_i, pair_j);
    // W is double-centred, so its entries i < j determine it (the diagonal is minus the row sums).
    int n_w = (n_leaves * (n_leaves - 1)) %/% 2;
    array[n_w] int w_i = off_first(n_leaves);
    array[n_w] int w_j = off_second(n_leaves);
    vector[n_w] w_obs = upper_entries(w_hat, w_i, w_j);
    matrix[n_w, n_w] w_chol = cholesky_decompose(w_cov);
    // w_cov is estimated from w_blocks blocks; integrating out the true covariance gives a
    // multivariate t with these degrees of freedom and scale (Sellentin & Heavens 2016).
    real w_nu = w_blocks - n_w;
    matrix[n_w, n_w] w_scale = sqrt((w_blocks - 1.0) / w_nu) * w_chol;
}

parameters {
    vector<lower=1>[n_events] times;                              // wait after the latest predecessor
    array[n_admixture] real<lower=0, upper=1> admixture_fractions; // share from the first source
    real mu_log_ibd;
    real<lower=0> sigma_log_ibd;
    real<lower=0> tau_ibd;
    vector[n_nodes] Ne_raw_ibd;
    real mu_log_snp;
    real<lower=0> sigma_log_snp;
    real<lower=0> tau_snp;
    vector[n_nodes] Ne_raw_snp;
}

transformed parameters {
    vector[n_events] cumulative_times = event_heights(times, n_pred, pred);   // event heights
    vector[n_nodes] node_t = branch_starts(cumulative_times, start_event);
    vector[n_nodes] node_end = branch_ends(cumulative_times, node_t, end_event, T_max);
    vector<lower=0>[n_nodes] Ne_ibd = ne_smooth(Ne_raw_ibd, mu_log_ibd, sigma_log_ibd, tau_ibd, node_t, node_end, ne_parent, ne_admix_idx,
                                         admix_event, event_nodes, admixture_fractions);
    vector<lower=0>[n_nodes] Ne_snp = ne_smooth(Ne_raw_snp, mu_log_snp, sigma_log_snp, tau_snp, node_t, node_end, ne_parent, ne_admix_idx,
                                         admix_event, event_nodes, admixture_fractions);
    array[n_bins] matrix[n_leaves, n_leaves] ibd_number = ibd_expected(
        Ne_ibd, node_t, node_end, start_event, end_event, cumulative_times, admixture_fractions,
        event_admix, event_nodes, n_open, open, u50, root_tail, lo, hi, n_leaves, pair_i, pair_j);
    matrix[n_leaves, n_leaves] W_centered = centred_drift(admixture_fractions, event_admix,
        event_nodes, node_t, node_end, Ne_snp, root, n_leaves);
}

model {
    times ~ exponential(0.01);
    admixture_fractions ~ beta(1.0, 1.0);
    mu_log_ibd ~ normal(log(15000), 0.53);
    sigma_log_ibd ~ normal(0, 0.3);
    tau_ibd ~ normal(0, 0.3);
    Ne_raw_ibd ~ std_normal();
    mu_log_snp ~ normal(log(15000), 0.53);
    sigma_log_snp ~ normal(0, 0.3);
    tau_snp ~ normal(0, 0.3);
    Ne_raw_snp ~ std_normal();
    target += poisson_lpmf(count_flat | fmax(ibd_flat(ibd_number, pair_i, pair_j) .* exposure, 1e-12));
    target += multi_student_t_cholesky_lpdf(w_obs | w_nu, upper_entries(W_centered, w_i, w_j), w_scale);
}

generated quantities {
    real lp_ibd;
    real chi2_ibd;
    {
        vector[n_bins * n_pairs] lam = fmax(ibd_flat(ibd_number, pair_i, pair_j) .* exposure, 1e-12);
        lp_ibd = poisson_lpmf(count_flat | lam);
        chi2_ibd = sum(square(to_vector(count_flat) - lam) ./ lam);
    }
    real lp_snp;
    real chi2_snp;
    {
        vector[n_w] w_model = upper_entries(W_centered, w_i, w_j);
        lp_snp = multi_student_t_cholesky_lpdf(w_obs | w_nu, w_model, w_scale);
        chi2_snp = dot_self(mdivide_left_tri_low(w_chol, w_obs - w_model));   // Hotelling T^2, n_w dof
    }
}
