# Tool functions for network.py
import os
import copy

import numpy as np

verify_dict = {}


def verify_collect(in_str, tag):
    if tag in verify_dict.keys():
        verify_dict[tag] += in_str
    else:
        verify_dict[tag] = in_str


def verify_print(path=None):
    for key, value in verify_dict.items():
        try:
            fpath = os.path.join(path, "verify-{}.txt".format(key))
        except TypeError:
            fpath = "verify-{}.txt".format(key)
        with open(fpath, "w") as f:
            f.write(value)
            f.close()


def get_lognormal(mu_in, sigma_in):
    # var_out, mu_out: variance and mean of the underlying normal distribution
    var_out = np.log((mu_in**2 + sigma_in**2) / mu_in**2)
    mu_out = np.log(abs(mu_in)) - var_out / 2.0
    return mu_out, np.sign(mu_in) * np.sqrt(var_out)


def calc_psc(psp_val, C_m, tau_m, tau_syn):
    if tau_m == tau_syn:
        PSC_right = calc_psc(psp_val, C_m, tau_m + 1e-8, tau_syn)
        PSC_left = calc_psc(psp_val, C_m, tau_m - 1e-8, tau_syn)
        PSC_e = (PSC_right + PSC_left) / 2.0
        print("tau_m, tau_syn, PSC_e = {}, {}, {}".format(tau_m, tau_syn, PSC_e))
    else:
        PSC_e_over_PSP_e = (
            (C_m) ** (-1)
            * tau_m
            * tau_syn
            / (tau_syn - tau_m)
            * (
                (tau_m / tau_syn) ** (-tau_m / (tau_m - tau_syn))
                - (tau_m / tau_syn) ** (-tau_syn / (tau_m - tau_syn))
            )
        ) ** (-1)
        PSC_e = PSC_e_over_PSP_e * psp_val
    return PSC_e


def get_weight_mtx(net_dict, lyr_spe=False):
    ctsp = net_dict["ctsp"]
    # ctsp_scr = ctsp['source']
    mtx_shape = (len(net_dict["populations"]), len(net_dict["populations"]))
    pscs, taus = np.zeros(mtx_shape), np.zeros(mtx_shape)
    for i, trg in enumerate(net_dict["populations"]):  # post
        for j, src in enumerate(net_dict["populations"]):  # pre
            psp = net_dict["psp_means"][i, j]
            if "E" in src:
                tau_syn = net_dict["neuron_params"]["tau_syn_ex"]
            else:
                tau_syn = net_dict["neuron_params"]["tau_syn_in"]
            pscs[i, j] = calc_psc(psp, ctsp["C_m"][i], ctsp["tau_m"][i], tau_syn)
            # pscs[i, j] = calc_psc(psp, ctsp[ctsp_scr]['C_m'][i], ctsp[ctsp_scr]['tau_m'][i], tau_syn)
            taus[i, j] = tau_syn  # verify
    verify_collect("psps=\n{}\n".format(net_dict["psp_means"]), "psc")
    verify_collect("pscs=\n{}\n".format(pscs), "psc")
    verify_collect("taus=\n{}\n".format(taus), "psc")
    return pscs


def eq_inh_conn(n_full, conn, lyr_gps=None, i2i2=True, threshold=0.03, line_factor=3.0):
    if lyr_gps is None:
        lyr_gps = [[0, 1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]]
    conn_eq = copy.deepcopy(conn)
    for lyr_pre in lyr_gps:
        for lyr_post in lyr_gps:
            # connectivity to be calculated
            e2e = e2i = i2e = i2i = 0.0
            e2i_max = e2i_sum = 0.0
            i2e_max = i2e_sum = 0.0
            i2i_max = i2i_sum = 0.0

            # index of pre and post excitatory
            exc_pre = lyr_pre[0]
            exc_post = lyr_post[0]

            # re-calculate connectivity
            # i to e
            for inh_pre in lyr_pre[1:]:
                i2e_max += n_full[exc_post] * n_full[inh_pre]
                i2e_sum += n_full[exc_post] * n_full[inh_pre] * conn[exc_post, inh_pre]

            # e to i
            for inh_post in lyr_post[1:]:
                e2i_max += n_full[exc_pre] * n_full[inh_post]
                e2i_sum += n_full[exc_pre] * n_full[inh_post] * conn[inh_post, exc_pre]

            # i to i
            if i2i2:
                for inh_pre in lyr_pre[1:]:
                    for inh_post in lyr_post[1:]:
                        i2i_max += n_full[inh_pre] * n_full[inh_post]
                        i2i_sum += (
                            n_full[inh_pre] * n_full[inh_post] * conn[inh_post, inh_pre]
                        )

            e2e = conn[exc_post, exc_pre]
            if e2i_max != 0.0:
                e2i = e2i_sum / e2i_max
            if i2e_max != 0.0:
                i2e = i2e_sum / i2e_max
            if i2i2 and i2i_max != 0.0:
                i2i = i2i_sum / i2i_max

            # re-assign connectivity
            conn_eq[exc_post, exc_pre] = e2e
            for inh_pre in lyr_pre[1:]:
                conn_eq[exc_post, inh_pre] = i2e
            for inh_post in lyr_post[1:]:
                conn_eq[inh_post, exc_pre] = e2i
            if i2i2:
                for inh_pre in lyr_pre[1:]:
                    for inh_post in lyr_post[1:]:
                        conn_eq[inh_post, inh_pre] = i2i

    np.savetxt("conn_ori.csv", conn, fmt="%6.4f", delimiter=",")
    np.savetxt("conn_equ.csv", conn_eq, fmt="%6.4f", delimiter=",")

    return conn_eq


# no using (using Bernoulli now)
def get_total_number_of_synapses(net_dict):
    N_full = net_dict["N_full"]
    number_N = len(N_full)
    conn_probs = net_dict["conn_probs"]
    prod = np.outer(N_full, N_full)
    n_syn_temp = np.log(1.0 - conn_probs) / np.log((prod - 1.0) / prod)
    N_full_matrix = np.column_stack((N_full for i in list(range(number_N))))
    K = ((n_syn_temp * (N_full_matrix).astype(int)) / N_full_matrix).astype(int)
    return K


# no using (using Bernoulli now)
def synapses_th_matrix(net_dict, stim_dict):
    N_full = net_dict["N_full"]
    conn_probs = stim_dict["conn_probs_th"]
    T_full = stim_dict["n_thal"]
    prod = (T_full * N_full).astype(float)
    n_syn_temp = np.log(1.0 - conn_probs) / np.log((prod - 1.0) / prod)
    K = ((n_syn_temp * (N_full).astype(int)) / N_full).astype(int)
    return K
