# Tool functions for network.py
import os
import copy

import numpy as np

def get_lognormal(mu_in, sigma_in):
    """Calculate the mean and standard deviation of the underlying normal distribution of a lognormal distribution."""
    # var_out, mu_out: variance and mean of the underlying normal distribution
    var_out = np.log((mu_in**2 + sigma_in**2) / mu_in**2)
    mu_out = np.log(abs(mu_in)) - var_out / 2.0
    return mu_out, np.sign(mu_in) * np.sqrt(var_out)


def calc_psc(psp_val, C_m, tau_m, tau_syn):
    """Calculate PSC according to given PSP and membrane parameters."""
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
    """Get the weights (PSCs) of the whole connectivity matrix."""
    ctsp = net_dict["ctsp"]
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
            taus[i, j] = tau_syn
    return pscs
