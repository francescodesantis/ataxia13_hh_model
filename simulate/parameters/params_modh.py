# Macica MNTB model with modified Na inactivation (h) kinetics; everything else as in params.py
# (same values as the parameters block of hh_macica_modh.nestml).
# Load in a notebook with  param_set = "params_modh"  and apply with  nest.SetDefaults(NEURON_MODEL, PARAMS).
import math

PARAMS = {
    # membrane
    "V_m_init": -63.0,     # mV
    "C_m": 10.0,           # pF
    "g_Na": 500.0,         # nS
    "g_Kv3_1": 150.0,      # nS
    "g_K_LT": 20.0,        # nS
    "g_L": 2.0,            # nS
    "E_Na": 50.0,          # mV
    "E_Kv3_1": -80.0,      # mV
    "E_K_LT": -80.0,       # mV
    "E_L": -63.0,          # mV
    "I_e": 0.0,            # pA
    "refr_T": 0.6,         # ms, refractory period
    "tau_syn_exc": 0.2,    # ms, excitatory synaptic alpha function

    # Kv3.1 (high threshold): activation n, slow modulation p
    "k_alpha_n": 0.2719, "eta_alpha_n": 0.04,    "k_beta_n": 0.1974, "eta_beta_n": 0.0,
    "k_alpha_p": 0.00713, "eta_alpha_p": -0.1942, "k_beta_p": 0.0935, "eta_beta_p": 0.0058,

    # K-LT (low threshold): activation l, inactivation r
    "k_alpha_l": 1.2,    "eta_alpha_l": 0.03512, "k_beta_l": 0.2248, "eta_beta_l": -0.0319,
    "k_alpha_r": 0.0438, "eta_alpha_r": -0.0053, "k_beta_r": 0.0562, "eta_beta_r": -0.0047,

    # Na: activation m, inactivation h (modified: default 0.000533, -0.0909, 7.87, 0.0691)
    "k_alpha_m": 76.4,    "eta_alpha_m": 0.037,   "k_beta_m": 6.93,  "eta_beta_m": -0.043,
    "k_alpha_h": 0.00013, "eta_alpha_h": -0.1216, "k_beta_h": 1.999, "eta_beta_h": 0.0384,
}

# Initial state: V_m = V_m_init and every gate at steady state at V_m_init, x = alpha / (alpha + beta).
# NEST does not recompute the initial state when parameters are changed with SetDefaults, so it is set here.
PARAMS["V_m"] = PARAMS["V_m_init"]
for g in "mhnplr":
    a = PARAMS[f"k_alpha_{g}"] * math.exp(PARAMS[f"eta_alpha_{g}"] * PARAMS["V_m_init"])
    b = PARAMS[f"k_beta_{g}"] * math.exp(PARAMS[f"eta_beta_{g}"] * PARAMS["V_m_init"])
    PARAMS[g] = a / (a + b)
