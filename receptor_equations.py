# Izhikevich and Receptors
izhikevich_eqs = """
dv/dt = (k*(v - v_r)*(v - v_t) - u - I_ampa)/C : volt
du/dt = a * (b * (v - v_r) - u) : amp
dtime/dt = 1 : second
"""
threshold_post = "v > v_peak"
reset_post = """
v = c_iz
u = u + d
"""
ampar_current_eqs = """
dg_ampa/dt = -g_ampa/tau_ampa : siemens
I_ampa = g_ampa * (v - V_ampa) : amp
"""
nmdar_eqs = """
dnmdar_fast/dt = -nmdar_fast/tau_fast : 1
dnmdar_slow/dt = -nmdar_slow/tau_slow : 1
g_mg = 1 / (1 + beta_nmdar * exp(alpha_nmdar * v) * Mg_0) : 1
g_ca_nmda = P0 * G_nmda * (I_f * nmdar_fast + I_s * nmdar_slow ) * g_mg : mmolar/volt/second
J_nmda = g_ca_nmda * (v - V_nmda) : mmolar / second
"""

calcium_eqs = """
J_decay = -(c - ca_rest)/tau_ca : mmolar / second
dc/dt = J_nmda + J_decay : mmolar
"""

# Synapse

synaptic_reset = """
g_ampa += g_ampa_basal
nmdar_fast += 1
nmdar_slow += 1
"""

# CaM Equations (Submodel A)
cam_eqs = """
R1 = k1f * c * icam - k1b * cacam : mmolar / second
R2 = k2f * c * cacam - k2b * ca2cam : mmolar / second
R3 = k3f * c * ca2cam - k3b * ca3cam : mmolar / second 
R4 = k4f * c * ca3cam - k4b * ca4cam : mmolar / second

dicam/dt = - R1 + R21 : mmolar
dcacam/dt = R1 - R2 : mmolar
dca2cam/dt = R2 - R3 : mmolar
dca3cam/dt = R3 - R4 : mmolar
dca4cam/dt = R4 - R5 - R6 - R7 - R19 + R20 - R25 - R26: mmolar
"""

# PKA Equations (Submodel B)
pka_eqs = """
R5 = kc1f * ca4cam * (AC1_T - camac1) - kc1b * camac1 : mmolar / second 
R6 = kc2f * ca4cam * (AC8_T - camac8) - kc2b * camac8 : mmolar / second
R7 = K_cat1 * camac1 : mmolar / second 
R8 = K_cat2 * camac8 : mmolar / second
R9 = K_cat3 * AC_T / (1 + K) : mmolar / second
R10 = kc3f * ca4cam * (PDE1_T - campde1) - kc3b * campde1 : mmolar / second
R11 = K_cat4 * pka * (PDE4B_T - PDE4B) / (K_m4 + (PDE4B_T - PDE4B)) - k10 * PDE4B : mmolar / second
R12 = K_cat4 * pka * (PDE4D_T - PDE4D) / (K_m4 + (PDE4D_T - PDE4D)) - k10 * PDE4D : mmolar / second
R13 = K_cat5 * PDE1_T * camp * (1 + (K_cat6/K_cat5 - 1) * campde1 / PDE1_T) / (K_m5 + camp) : mmolar / second
R14 = K_cat7 * PDE4B_T * camp * (1 + (K_cat8/K_cat7 - 1) * PDE4B / PDE4B_T) / (K_m7 + camp) : mmolar / second
R15 = K_cat9 * PDE4D_T * camp * (1 + (K_cat10/K_cat9 - 1) * PDE4D / PDE4D_T) / (K_m9 + camp) : mmolar / second
R16 = k17f * R2C2 * camp**2 - k17b * R2C2camp2 : mmolar / second
R17 = k18f * R2C2camp2 * camp**2 - k18b * R2C2camp4 : mmolar / second
R18 = k19b * R2C2camp4 - 0.5 * k19f * pka**3 : mmolar / second

dcamac1/dt = R5 : mmolar
dcamac8/dt = R6 : mmolar
dcampde1/dt = R10 : mmolar
dPDE4B/dt = R11 : mmolar
dPDE4D/dt = R12 : mmolar
dR2C2/dt = -R16 : mmolar
dR2C2camp2/dt = R16 - R17: mmolar
dR2C2camp4/dt = R17 - R18: mmolar
dcamp/dt = R7 + R8 + R9 - R13 - R14 - R15 - 2*R16 - 2*R17 : mmolar
dpka/dt = 2 * R18 : mmolar
"""

# PP2B Equations (Submodel C)
PP2B_eqs = """
R19 = kc4f * ca4cam * ca4canb : mmolar / second 
R20 = (kc4b1 * camcana * c**n2) / (K_d2**n2 + c**n2) : mmolar / second
R21 = kc4b2 * camcana * (1 - (c**n2) / (K_d2**n2 + c**n2)) : mmolar/second

ca4canb = ((PP2B_T - camcana) * c**n1) / (K_d1**n1 + c**n1) : mmolar
dcamcana/dt = R19 - R20 - R21 : mmolar

"""

# PP1 Equations (Submodel D)
PP1_eqs = """
R22 = K_cat11 * pka * I1i / (K_m11 + I1i) : mmolar / second
R23 = K_cat12 * PP2A * I1PP1 / (K_m12 + I1PP1) : mmolar / second
R24 = K_cat13 * (camcana + 0.05 * ca4canb) * I1PP1 / (K_m13 + I1PP1) : mmolar / second

dI1PP1/dt = R22 - R23 - R24 : mmolar
I1i = I1_T - I1PP1 : mmolar
PP1 = PP1_T - I1PP1 : mmolar
"""

# CaMKII Equation (Submodel E)
camkii_eqs = """
R25 = kc5f * icamkii * ca4cam - kc5b1 * camcamkii : mmolar / second 
R26 = kc5f * camkii * ca4cam - kc5b2 * camcamkii_p : mmolar / second
R27 = K_cat14 * (1 - ((icamkii**2) / (CAMKII_T**2))) * camcamkii : mmolar / second 
R28 = K_cat15 * PP1 * camcamkii_p / (K_m15 + camcamkii_p) : mmolar / second
R29 = K_cat16 * PP2A * camcamkii_p / (K_m16 + camcamkii_p) : mmolar / second
R30 = K_cat15 * PP1 * camkii / (K_m15 + camkii) : mmolar / second
R31 = K_cat16 * PP2A * camkii / (K_m16 + camkii) : mmolar / second 

icamkii = CAMKII_T - camcamkii - camcamkii_p - camkii : mmolar

dcamcamkii/dt = R25 - R27 + R28 + R29 : mmolar
dcamcamkii_p/dt = R26 + R27 - R28 - R29 : mmolar
dcamkii/dt = -R26 - R30 - R31 : mmolar
camkii_act = camcamkii + camcamkii_p : mmolar
"""

# PKA Removal by PP2B (currently unused in the model)
pka_removal = """
Rr1 = krf * R2C2 * APP2B / (K_m17 + APP2B) - krb * R2C2_r : mmolar / second
Rr2 = krf * R2C2camp2 * APP2B / (K_m17 + APP2B) - k2b * R2C2camp2_r : mmolar / second
Rr3 = krf * R2C2camp4 * APP2B / (K_m17 + APP2B) - k2b * R2C2camp4_r : mmolar / second
Rr4 = -k17b * R2C2camp2_r : mmolar / second
Rr5 = -k18b * R2C2camp4_r : mmolar / second

APP2B = 0.05 * ca4canb + camcana : mmolar
dR2C2_r/dt = Rr1 + Rr4 : mmolar
dR2C2camp2_r/dt = Rr2 - Rr4 + Rr5 : mmolar
dR2C2camp4_r/dt = Rr3 - Rr5 : mmolar
"""

# # e-LTP
# ampar_eqs = """
# R_ampa1 = k_camkii_ltp * camkii_act : siemens / second
# R_ampa2 = k_pka_ltp * pka : siemens / second
# R_ampa3 = k_pp2b_ltd * camcana : siemens / second
# R_ampa4 = k_pp1_ltd * PP1 : siemens / second
# R_ampa_decay = (gampa_bar_e - g_ampa_basal) / tau_gampa_b : siemens / second
# dgampa_bar_e/dt = R_ampa1 + R_ampa2 - R_ampa3 - R_ampa4 - R_ampa_decay : siemens
# """

ampar_eqs = """
R_ampa1 = k_camkii_ltp * camkii_act : siemens / second
R_ampa2 = k_pka_ltp * pka : siemens / second
R_ampa3 = k_pp2b_ltd * (1 / (1 + exp(-k_pp2b_logistic * camcana)) - 0.5) * 1*uM : siemens / second
R_ampa4 = k_pp1_ltd * PP1 : siemens / second
R_ampa_decay = (gampa_bar_e - g_ampa_basal) / tau_gampa_b : siemens / second
dgampa_bar_e/dt = R_ampa1 + R_ampa2 - R_ampa3 - R_ampa4 - R_ampa_decay : siemens
"""

# l-LTP Equations
# ----------------------------------------------------------------------------------------

c_nuc_eq = """
c_nuc = c/2 : mmolar
"""

camkiv_eq = """
dcamkk/dt = k_act2_post * c_nuc**4 / (c_nuc**4 + K_nuc_post**4) - k_deact2_post * camkk : mmolar
dcamkiv/dt = k_act3_post * camkk * c_nuc**4 / (c_nuc**4 + K_nuc_post**4) - k_deact3_post * camkiv : mmolar
"""

mapk_syn_eq = """
draf_syn/dt = - k_f_raf * raf_syn + k_b_raf_post * rafp_syn : mmolar
k_f_raf = int(camp > 0.06*uM) * k_f_raf_max + k_f_raf_basal : hertz
rafp_syn = Raf_tot_post - raf_syn : mmolar
dmapkk_syn/dt = - k_f_MAPKK_post * rafp_syn * mapkk_syn / (mapkk_syn + K_MKK_post) + k_b_MAPKK_post * mapkkp_syn / (mapkkp_syn + K_MKK_post) : mmolar
dmapkkpp_syn/dt = k_f_MAPKK_post * rafp_syn * mapkkp_syn / (mapkkp_syn + K_MKK_post) - k_b_MAPKK_post * mapkkpp_syn / (mapkkpp_syn + K_MKK_post) : mmolar
mapkkp_syn = MAPKK_tot_post - mapkk_syn - mapkkpp_syn : mmolar
dmapk_syn/dt =  - k_f_MAPK_post * mapkkpp_syn * mapk_syn / (mapk_syn + K_MK_post) + k_b_MAPK_post * mapkp_syn / (mapkp_syn + K_MK_post) : mmolar
dmapkpp_syn/dt = k_f_MAPK_post * mapkkpp_syn * mapkp_syn / (mapkp_syn + K_MK_post) - k_b_MAPK_post * mapkpp_syn / (mapkpp_syn + K_MK_post) : mmolar
mapkp_syn = MAPK_tot_post - mapk_syn - mapkpp_syn : mmolar
"""

mapk_soma_eq = """
draf_soma/dt = - k_f_raf * raf_soma + k_b_raf_post * rafp_soma : mmolar
rafp_soma = Raf_tot_post - raf_soma : mmolar
dmapkk_soma/dt = - k_f_MAPKK_post * rafp_soma * mapkk_soma / (mapkk_soma + K_MKK_post) + k_b_MAPKK_post * mapkkp_soma / (mapkkp_soma + K_MKK_post) : mmolar
dmapkkpp_soma/dt = k_f_MAPKK_post * rafp_soma * mapkkp_soma / (mapkkp_soma + K_MKK_post) - k_b_MAPKK_post * mapkkpp_soma / (mapkkpp_soma + K_MKK_post) : mmolar
mapkkp_soma = MAPKK_tot_post - mapkk_soma - mapkkpp_soma : mmolar
dmapk_soma/dt =  - k_f_MAPK_post * mapkkpp_soma * mapk_soma / (mapk_soma + K_MK_post) + k_b_MAPK_post * mapkp_soma / (mapkp_soma + K_MK_post) : mmolar
dmapkpp_soma/dt = k_f_MAPK_post * mapkkpp_soma * mapkp_soma / (mapkp_soma + K_MK_post) - k_b_MAPK_post * mapkpp_soma / (mapkpp_soma + K_MK_post) - k_nuc_MAPK_post * pka * mapkpp_soma + k_cyt_MAPK_post * mapk_nuc : mmolar
mapkp_soma = MAPK_tot_post - mapk_soma - mapkpp_soma : mmolar
dmapk_nuc/dt = k_nuc_MAPK_post * pka * mapkpp_soma - k_cyt_MAPK_post * mapk_nuc : mmolar
"""

tag_tf_eq = """
dtag1/dt = k_phos1 * camkii_act * (1 - tag1) - k_deph1 * tag1 : 1
dtag2/dt = k_phos2 * pka * (1 - tag2) - k_deph2 * tag2 : 1
dtag3/dt = k_phos3 * mapkpp_syn * (1 - tag3) - k_deph3 * tag3 : 1
dtf1/dt = k_phos4 * camkiv * (1 - tf1) - k_deph4 * tf1 : 1
dtf2/dt = k_phos5 * mapk_nuc * (1 - tf2) - k_deph5 * tf2 : 1
TAG = tag1 * tag2 * tag3 : 1
dGPROD/dt = k_syn_post * tf1 * tf2 / ((tf1 + K1_post) * (tf2 + K2_post)) + k_synbas_post - k_deg_post * GPROD : mmolar
"""

weight_factor_eq = """
dW/dt = k_w_post * TAG * GPROD * P / (P + K_p_post) - W / tau_w_post : 1
dP/dt = V_p_post - uM * k_w_post * TAG * GPROD * P / (P + K_p_post) - P / tau_p_post : mmolar
"""

ampar_late_eqs = """
gampa_bar_l = k_late * W : siemens
Dgampa_bar_e = gampa_bar_e - g_ampa_basal : siemens
Dgampa_bar_l = gampa_bar_l - g_ampa_basal : siemens
gampa_bar_tot = g_ampa_basal + Dgampa_bar_e + Dgampa_bar_l : siemens
"""