import math

PARAMS = {
    # membrane
    "V_m_init": -62.7,     # mV  (resting potential of this set, so that the slow gate r starts at steady state)
    "C_m": 10.0,           # pF
    "g_Na": 500.0,         # nS
    "g_Kv3_1": 150.0,      # nS
    "g_K_LT": 15.0,        # nS  (params_modh: 20, params_modh_lt_r: 60 nS)
    "g_L": 2.0,            # nS
    "E_Na": 50.0,          # mV
    "E_Kv3_1": -80.0,      # mV
    "E_K_LT": -80.0,       # mV
    "E_L": -60.0,          # mV
    "I_e": 0.0,            # pA
    "refr_T": 0.6,         # ms, refractory period
    "tau_syn_exc": 0.2,    # ms, excitatory synaptic alpha function

    # Kv3.1 (high threshold): activation n, slow modulation p
    "k_alpha_n": 0.2719, "eta_alpha_n": 0.04,    "k_beta_n": 0.1974, "eta_beta_n": 0.0,
    "k_alpha_p": 0.00713, "eta_alpha_p": -0.1942, "k_beta_p": 0.0935, "eta_beta_p": 0.0058,

    # K-LT (low threshold): activation l, inactivation r
    "k_alpha_l": 1.2,    "eta_alpha_l": 0.03512, "k_beta_l": 0.2248, "eta_beta_l": -0.0319,
    "k_alpha_r": 2.085e-05, "eta_alpha_r": -0.05333, "k_beta_r": 0.0005843, "eta_beta_r": 0.01333,
    # params_modh: 0.0438, -0.0053, 0.0562, -0.0047 (r ~ 0.44 at every V, tau_r 6-14 ms).
    # Here r is a slow voltage-dependent inactivation: r_inf = 0.5 at -50 mV, slope 15 mV
    # (r_inf 0.88 at -80, 0.70 at -63, 0.34 at -40, 0.12 at -20 mV);
    # tau_r 224 ms at -100, 593 at -80, 1173 at -63, 1928 at -40, 1968 at -20, 768 at +60 mV before the x Q speed-up below (÷ 3 after it).

    # Na: activation m, inactivation h (modified: default 0.000533, -0.0909, 7.87, 0.0691)
    "k_alpha_m": 76.4,    "eta_alpha_m": 0.037,   "k_beta_m": 6.93,  "eta_beta_m": -0.043,
    "k_alpha_h": 0.00013, "eta_alpha_h": -0.1216, "k_beta_h": 1.999, "eta_beta_h": 0.0384,
}

# Every gate rate x Q: a temperature-like speed-up of all kinetics (voltage dependences unchanged).
# Q = 3 is a Q10 of about 2.3 from room temperature (Wang 1998, Macica 2003) to 35 °C (Choudhury 2020, REF4).
# Exploratory: with the room-temperature kinetics no K-LT setting gives both phasic firing and an AP shaped by Kv3.
Q = 3.0
for g in "mhnplr":
    PARAMS[f"k_alpha_{g}"] *= Q
    PARAMS[f"k_beta_{g}"] *= Q

# Initial state: V_m = V_m_init and every gate at steady state at V_m_init, x = alpha / (alpha + beta).
# NEST does not recompute the initial state when parameters are changed with SetDefaults, so it is set here.
PARAMS["V_m"] = PARAMS["V_m_init"]
for g in "mhnplr":
    a = PARAMS[f"k_alpha_{g}"] * math.exp(PARAMS[f"eta_alpha_{g}"] * PARAMS["V_m_init"])
    b = PARAMS[f"k_beta_{g}"] * math.exp(PARAMS[f"eta_beta_{g}"] * PARAMS["V_m_init"])
    PARAMS[g] = a / (a + b)
