
struct result
{
    double tau, alpha, alphap, t, tau_f, alpha_f, alphap_f, tau_c, eta, regression_dtau, Dalpha, Dalphap, Dtau_f, Dalpha_f, Dtau_c, Deta;
};  

struct result tauf_tauc(double *TAU, double *WAVLEN, int NUM_WAV, char *apriori_type[], char physical_forcing, char compute_errors, double Dtau, double ref_wavlen, int fit_degree);
