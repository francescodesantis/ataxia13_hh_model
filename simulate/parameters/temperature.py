"""Temperature scaling of a parameter set with Q10 factors.

All kinetics of the model come from room-temperature recordings (Wang 1998: 20-22 °C; Macica 2003: 22-25 °C),
so the reference temperature is T_ref = 22 °C. At T, every rate of a channel's gates is multiplied by
q10[channel] ** ((T - T_ref) / 10) and every maximal conductance by q10_g ** ((T - T_ref) / 10).
Voltage dependences (eta_*) are not changed: no shift of the half-activation voltages above 20 °C was found
for Na (Schwarz 1986) or for the K and h conductances of VCN octopus cells (Cao & Oertel 2005).

Note: scaling only the rates by phi is the same as the room-temperature model with C_m x phi (time rescaled
by phi). What changes the AP is the ratio of the kinetic and conductance Q10s, and the difference between the
Q10s of the channels (a uniform factor does not change the Kv3 vs K-LT balance).

Usage:
    from parameters.params_modh_lt_r import PARAMS
    from parameters.temperature import apply_temperature, Q10, Q10_G
    P35 = apply_temperature(PARAMS, 35.0, Q10, Q10_G)
"""
import math

# Gates of each channel: Na = m (activation), h (inactivation); Kv3 = n (activation), p (slow modulation);
# K-LT = l (activation), r (inactivation)
GATES = {"Na": "mh", "Kv3": "np", "K_LT": "lr"}
CONDUCTANCES = ["g_Na", "g_Kv3_1", "g_K_LT", "g_L"]

# Default Q10 of the gating rates (kinetics), from 22 °C to 35-36 °C.
# Ranges are wide and voltage dependent; these are middle values to start from, not fitted.
Q10 = {
    # Schwarz 1986 (Pflugers Arch 406:397), rat myelinated nerve: Q10 of time-to-peak and inactivation tau
    # 1.8-2.1 between 20 and 40 °C (abstract read). Fohlmeister 2015 (retinal ganglion cell model): 2.2 for
    # activation and inactivation. Not measured in the auditory brainstem. Certainty: medium.
    "Na": 2.0,
    # Ranjan et al. 2019 (Front Cell Neurosci 13:358, Fig. 7B), rat Kv3.1 in CHO cells, activation tau:
    # Q10 about 2-2.5 (flat in V) from 15 to 25 °C, about 5-6 near -10..+20 mV and 2.3 at +70 mV from 25 to 35 °C
    # (read from the figure). No Kv3.3 Q10, no deactivation Q10 published. Value between the two ranges;
    # certainty: low (strongly voltage dependent; 25-35 °C fast currents may be limited by the voltage clamp).
    "Kv3": 3.0,
    # Ranjan et al. 2019, Kv1.1 in CHO cells, activation tau: Q10 about 5 (15-25 °C), 3-4 (25-35 °C);
    # inactivation tau Q10 2.7 in their model. Cao & Oertel 2005 (J Neurophysiol 94:821), g_KL of mouse VCN
    # octopus cells, 23-33 °C: kinetic Q10s 1.8-4.6. Rothman & Manis 2003 model code (ModelDB 37857) uses
    # 3 ** ((celsius - 22) / 10) on all rates (assumed, not measured). Certainty: medium.
    "K_LT": 3.0,
}

# Default Q10 of the maximal conductances (g_Na, g_Kv3_1, g_K_LT, g_L).
# Rodriguez, Sigg & Bezanilla 1998 (J Gen Physiol 112:223): Shaker single-channel conductance Q10 1.44 (8-18 °C).
# Schwarz 1986: peak Na current Q10 1.1 (20-40 °C). Cao & Oertel 2005: peak g_KH Q10 about 1, peak g_KL Q10 2.
# A single value of 1.3 is a compromise; certainty: low. A dict {"g_Na": ..., ...} gives one Q10 per conductance.
Q10_G = 1.3


def apply_temperature(PARAMS, T, q10, q10_g, T_ref=22.0):
    """Return a copy of PARAMS at temperature T (°C).

    q10:   dict channel -> Q10 of the gating rates ("Na", "Kv3", "K_LT")
    q10_g: Q10 of the maximal conductances, a number or a dict {"g_Na": ..., "g_Kv3_1": ..., "g_K_LT": ..., "g_L": ...}
    The initial state is recomputed: V_m = V_m_init and each gate at steady state at V_m_init.
    At T = T_ref the result equals PARAMS.
    """
    P = dict(PARAMS)
    x = (T - T_ref) / 10                                  # 0 at T_ref: every factor is exactly 1

    # gating rates
    for channel, gates in GATES.items():
        for g in gates:
            P[f"k_alpha_{g}"] *= q10[channel] ** x
            P[f"k_beta_{g}"] *= q10[channel] ** x

    # maximal conductances
    for name in CONDUCTANCES:
        P[name] *= (q10_g[name] if isinstance(q10_g, dict) else q10_g) ** x

    # Initial state: V_m = V_m_init and every gate at steady state at V_m_init, x = alpha / (alpha + beta).
    # NEST does not recompute the initial state when parameters are changed with SetDefaults, so it is set here.
    P["V_m"] = P["V_m_init"]
    for g in "mhnplr":
        a = P[f"k_alpha_{g}"] * math.exp(P[f"eta_alpha_{g}"] * P["V_m_init"])
        b = P[f"k_beta_{g}"] * math.exp(P[f"eta_beta_{g}"] * P["V_m_init"])
        P[g] = a / (a + b)
    return P
