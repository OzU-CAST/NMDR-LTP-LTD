from brian2.units import *

minute = 60 * second
hour = 60 * minute

#! Izhikevich Constants

v_r = -65 * mV
v_t = -40 * mV
a = 0.03 / ms
b = -2 / Gohm
c_iz = -50 * mV
d = 100 * pA
v_peak = 35 * mV
C = 100 * pF
k = 0.7 / (volt * Mohm)

#! AMPAR and NMDAR Costants

tau_ampa = 5 * ms  # Izhikevich large scale
tau_fast = 50 * ms  # (Shouval et al., 2002)
tau_slow = 200 * ms  # (Shouval et al., 2002)
# ? gampa_bar = 2.1 * nsiemens  # (Wang, 2002)
gampa_bar = 5 * nsiemens  # So that it lines up with Gerstner's figure
V_ampa = 0 * mV
V_nmda = 130 * mV  # (Shouval et al., 2002)
alpha_nmdar = -0.062 / mV  # (Shouval et al., 2002)
Mg_0 = 1 * mM  # (Shouval et al., 2002)
beta_nmdar = 1 / (3.57 * mM)  # (Shouval et al., 2002)
P0 = 0.5
G_nmda = -(1 / 500) * uM / (ms * mV)
I_f = 0.5
I_s = 0.5
ca_rest = 0.07 * uM
tau_ca = 50 * ms

#! CaM Submodel (Submodel A)

k1f = 2.5 / (uM * second)  # Formation of CaCaM
k1b = 50 / second  # Formation of CaCaM
k2f = 88.25 / (uM * second)  # Formation of Ca2CaM
k2b = 50 / second  # Formation of Ca2CaM
k3f = 12.5 / (uM * second)  # Formation of Ca3CaM
k3b = 1250 / second  # Formation of Ca3CaM
k4f = 250 / (uM * second)  # Formation of Ca4CaM
k4b = 1250 / second  # Formation of Ca4CaM

CaM_T = (17.7 / 0.5) * uM  # Total CaM concentration

#! PKA Activation Submodel (Submodel B)

kc1f = 50 / (uM * second)  # Activation of AC1
kc1b = 1 / second  # Activation of AC1
kc2f = 20 / (uM * second)  # Activation of AC8
kc2b = 1 / second  # Activation of AC8
K_cat1 = 2.843 / second  # Converting ATP into cAMP by AC1
K_cat2 = 2.843 / second  # Converting ATP into cAMP by AC8
K_cat3 = 2 / second  # Converting ATP into cAMP by AC*
K = 20  # Converting ATP into cAMP by AC*
kc3f = 100 / (uM * second)  # Activation of PDE1
kc3b = 1 / second  # Activation of PDE1
K_cat4 = 18 / second  # Phosphorylation of PDE4B/D by PKA
K_m4 = 25 * uM  # Phosphorylation of PDE4B/D by PKA
k10 = 0.25 / second  # Phosphorylation of PDE4B/D by PKA
K_cat5 = 1.7 / second  # Converting cAMP into AMP by PDE1
K_cat6 = 10 / second  # Converting cAMP into AMP by PDE1
K_m5 = 10 * uM  # Converting cAMP into AMP by PDE1
K_cat7 = 1.56 / second  # Converting cAMP into AMP by PDE4B
K_cat8 = 3.12 / second  # Converting cAMP into AMP by PDE4B
K_m7 = 4.5 * uM  # Converting cAMP into AMP by PDE4B
K_cat9 = 5.4 / second  # Converting cAMP into AMP by PDE4D
K_cat10 = 10.8 / second  # Converting cAMP into AMP by PDE4B
K_m9 = 1.5 * uM  # Converting cAMP into AMP by PDE4B
k17f = 8 / ((uM**2) * second)  # Association of cAMP and PKA complex (1)
k17b = 0.02 / second  # Association of cAMP and PKA complex (1)
k18f = 0.7 / ((uM**2) * second)  # Association of cAMP and PKA complex (2)
k18b = 0.2 / second  # Association of cAMP and PKA complex (2)
k19f = 0.25 / ((uM**2) * second)  # Releasing of PKA catalytic subunit
k19b = 0.0016 / second  # Releasing of PKA catalytic subunit

AC1_T = 2.5 * uM  # Total AC1 concentration
AC8_T = 0.625 * uM  # Total AC8 concentration
AC_T = 2.5 * uM  # Total concentration of calcium-independent AC
PDE1_T = 4 * uM  # Total concentration of PDE1
PDE4B_T = 1 * uM  # Total concentration of PDE4B
PDE4D_T = 1 * uM  # Total concentration of PDE4D
R2C2_T = 1.2 * uM  # Total concentration of PKA complex

#! PP2B Submodel (Submodel C)

kc4f = 46 / (uM * second)  # Full activation of PP2B
K_d1 = 0.5 * uM  # Full activation of PP2B
n1 = 1.8  # Full activation of PP2B
kc4b1 = 0.0012 / second  # Dissociation of Ca4CaM from PP2B (high Ca2+)
K_d2 = 0.1 * uM  # Dissociation of Ca4CaM from PP2B (high Ca2+)
n2 = 3  # Dissociation of Ca4CaM from PP2B (high Ca2+)
kc4b2 = 2 / second  # Dissociation of Ca4CaM from PP2B (low Ca2+)

PP2B_T = 2.1 * uM  # Total concentration of PP2B

#! PP1 Submodel (Submodel D)

K_cat11 = 1.4 / second  # Phosphorylation of I1 by PKA
K_m11 = 5 * uM  # Phosphorylation of I1 by PKA
K_cat12 = 2 / second  # Dephosphorylation of I1P by PP2A
K_m12 = 16 * uM  # Dephosphorylation of I1P by PP2A
K_cat13 = 2.8 / second  # Dephosphorylation of I1P by PP2B
K_m13 = 3 * uM  # Dephosphorylation of I1P by PP2B

PP2A = 0.11111 * uM  # Concentration of PP2A
PP1_T = 3.5 * uM  # Total concentration of PP1
I1_T = 1.5 * uM  # Total concentration of I1

#! CaMKII Submodel (Submodel E)

kc5f = 21 / (uM * second)  # Activation of CaMKII
kc5b1 = 1.1 / second  # Activation of CaMKII
kc5b2 = 0.0011 / second  # Association of Ca4CaM and CaMKII
K_cat14 = 1.2 / second  # Autophosphorylation of CaMCaMKII
K_cat15 = 1.72 / second  # Dephosphorylation of CaMCaMKII_p by PP1
K_m15 = 11 * uM  # Dephosphorylation of CaMCaMKII_p by PP1
K_cat16 = 2 / second  # Dephosphorylation of CaMCaMKII_p by PP2A
K_m16 = 16 * uM  # Dephosphorylation of CaMCaMKII_p by PP2A

CAMKII_T = 20 * uM  # Total concentration of CaMKII


#! PKA Removal

krf = 0.25 / second
krb = (1 / 600) / second
K_m17 = 3 * uM

#! E-LTP and LTD
k_camkii_ltp = 0.1 * nsiemens / (uM * second)
k_pka_ltp = 0.1 * nsiemens / (uM * second)
k_pp2b_ltd = 0.25 * nsiemens / (uM * second)
k_pp1_ltd = 0.00135 * nsiemens / (uM * second)
# k_camkii_ltp = 8.47706e-08 * siemens / (second * molar)
# k_pka_ltp    = 1.37875e-06 * siemens / (second * molar)
# k_pp2b_ltd   = 4.78978e-07 * siemens / (second * molar)
# k_pp1_ltd    = 1.85434e-08 * siemens / (second * molar)
k_pp2b_logistic = 5e2 / uM
g_ampa_basal = 5 * nsiemens
tau_gampa_b = 240 * second

#! L-LTP
#! ------------------------------------------------------------------------------------------------

#! CAMKIV Module Constants -------------------------------------------------
K_nuc_post = 0.3 * uM  # Nuclear Michaelis const.
k_act2_post = 2.5 * uM / minute  # Activation rate 2
k_deact2_post = 5 / minute  # Deactivation rate 2
k_act3_post = 10 / minute  # Activation rate 3
k_deact3_post = 0.05 / minute  # Deactivation rate 3

# MAPK Module Constants --------------------------------------------------------------
Raf_tot_post = 0.25 * uM  # Conserved total amount
Raf_p_init = 0.018 * uM  # Initial Raf_p concentration
MAPKK_tot_post = 0.25 * uM  # Conserved total amount
MAPK_tot_post = 0.25 * uM  # Conserved total amount
MAPK_p_init = 0.01 * uM
k_f_raf_basal = 0.0075 / minute  # Rate constant (min)
k_f_raf_max = 4 * 0.41 / minute  # Rate constant (max)
k_b_raf_post = 0.12 / minute  # Rate constant
k_f_MAPKK_post = 0.6 / minute  # Rate constant
k_b_MAPKK_post = (
    0.025 * uM / minute
)  # Rate constant #TODO min^-1 in article, should be uM * min^-1
k_f_MAPK_post = 0.52 / minute  # Rate constant
k_b_MAPK_post = 0.025 * uM / minute  # Rate constant
K_MK_post = 0.25 * uM  # Michaelis constant
K_MKK_post = 0.25 * uM  # Michaelis constant
k_nuc_MAPK_post = 100.0 / (uM * minute)  # Rate constant
k_cyt_MAPK_post = 2.5 / minute  # Rate constant


# Tag and TF Constants

k_phos1 = 0.05 / (uM * minute)
k_phos2 = 2.0 / (uM * minute)
k_phos3 = 0.06 / (uM * minute)
k_phos4 = 0.12 / (uM * minute)
k_phos5 = 4.0 / (uM * minute)
k_deph1 = 0.02 / minute
k_deph2 = 0.2 / minute
k_deph3 = 0.017 / minute
k_deph4 = 0.03 / minute
k_deph5 = 0.1 / minute

# GPROD, W and P Constants

k_syn_post = 1.0 * uM / minute
k_synbas_post = 0.0004 * uM / minute
k_deg_post = 0.01 / minute
K1_post = 1.0
K2_post = 1.0
k_w_post = 2.0 / (uM * minute)
tau_w_post = 140000 * minute
K_p_post = 0.03 * uM
V_p_post = (
    0.0003 * uM / minute
)  # TODO uM^-1 * min^-1 in the article, should be uM * min^-1
tau_p_post = 1000 * minute

# L-LTP
W_0 = 0.19
k_late = g_ampa_basal / W_0