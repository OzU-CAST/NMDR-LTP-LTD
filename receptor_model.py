from brian2 import *
from receptor_equations import *
from receptor_constants import *
from input import Input
import receptor_settings
import time

defaultclock.dt = 0.1*ms
monitordt = 0.01 * second

# Create presynaptic input
input = Input(
    receptor_settings.SIGNAL_TYPE,
    receptor_settings.NUM_OF_TRAINS,
    receptor_settings.SIGNAL_START,
    receptor_settings.EXTRA_TIME,
)

# Generate presynaptic neuron
pre_neuron = NeuronGroup(
    1, input.equation, threshold=input.condition, reset=input.reset
)
# Generate postsynaptic neuron
post_equations = izhikevich_eqs + ampar_current_eqs + nmdar_eqs + calcium_eqs
# e-LTP
post_equations += cam_eqs + pka_eqs + PP2B_eqs + PP1_eqs + camkii_eqs + ampar_eqs
# l-LTP
post_equations += (
    camkiv_eq
    + mapk_syn_eq
    + mapk_soma_eq
    + tag_tf_eq
    + weight_factor_eq
    + c_nuc_eq
    + ampar_late_eqs
)

test_neuron = NeuronGroup(
    1, post_equations, threshold=threshold_post, reset=reset_post, method="euler"
)

# Generate Synapse

S = Synapses(pre_neuron, test_neuron, on_pre=synaptic_reset)
S.connect()

# Initial values (Presynaptic)
input.set_initial_vals(pre_neuron)

# Initial values (Postsynaptic)
test_neuron.v = -65 * mV
test_neuron.c = ca_rest
test_neuron.icam = CaM_T
test_neuron.gampa_bar_e = g_ampa_basal
test_neuron.R2C2 = R2C2_T
test_neuron.pka = 0.0394 * uM
test_neuron.PDE4B = PDE4B_T
test_neuron.PDE4D = PDE4D_T
test_neuron.raf_soma = Raf_tot_post - Raf_p_init
test_neuron.raf_syn = Raf_tot_post - Raf_p_init
test_neuron.mapkk_syn = MAPKK_tot_post
test_neuron.mapkk_soma = MAPKK_tot_post
test_neuron.mapk_syn = MAPK_tot_post
test_neuron.mapk_soma = MAPK_tot_post
test_neuron.mapkpp_syn = 0.01 * uM
test_neuron.mapkpp_soma = 0.01 * uM
test_neuron.mapk_nuc = 0.005 * uM
test_neuron.W = W_0
test_neuron.P = 0.3 * uM

# pre_monitored_vars = "t_theta"
post_monitored_vars = ("v","camkii_act", "pka", "I_ampa", "PP1", "Dgampa_bar_e", "camkiv",
                       "mapkpp_syn", "mapk_nuc", "tag1", "tag2", "tag3", "TAG", "GPROD", "W",
                       "gampa_bar_l", "Dgampa_bar_l", "gampa_bar_tot", "c", "tf1", "tf2", 'camcana', 'gampa_bar_e', "time_step")

# pre_monitor = StateMonitor(pre_neuron, pre_monitored_vars, record=True)
post_monitor = StateMonitor(test_neuron, post_monitored_vars, record=True, dt=monitordt)

start_time = time.time()
run(20 * second)
finish_time = time.time()
print("\nSimulation time: {} minutes".format(round((finish_time - start_time) / 60, 3)))

# filename = 'tbs2'
#
# np.save(f'..//data//{filename}//v', post_monitor.v[0])
# np.save(f'..//data//{filename}//camkii_act', post_monitor.camkii_act[0])
# np.save(f'..//data//{filename}//pka', post_monitor.pka[0])
# np.save(f'..//data//{filename}//I_ampa', post_monitor.I_ampa[0])
# np.save(f'..//data//{filename}//PP1', post_monitor.PP1[0])
# np.save(f'..//data//{filename}//Dgampa_bar_e', post_monitor.Dgampa_bar_e[0])
# np.save(f'..//data//{filename}//camkiv', post_monitor.camkiv[0])
# np.save(f'..//data//{filename}//mapkpp_syn', post_monitor.mapkpp_syn[0])
# np.save(f'..//data//{filename}//mapk_nuc', post_monitor.mapk_nuc[0])
# np.save(f'..//data//{filename}//tag1', post_monitor.tag1[0])
# np.save(f'..//data//{filename}//tag2', post_monitor.tag2[0])
# np.save(f'..//data//{filename}//tag3', post_monitor.tag3[0])
# np.save(f'..//data//{filename}//TAG', post_monitor.TAG[0])
# np.save(f'..//data//{filename}//GPROD', post_monitor.GPROD[0])
# np.save(f'..//data//{filename}//W', post_monitor.W[0])
# np.save(f'..//data//{filename}//gampa_bar_l', post_monitor.gampa_bar_l[0])
# np.save(f'..//data//{filename}//Dgampa_bar_l', post_monitor.Dgampa_bar_l[0])
# np.save(f'..//data//{filename}//gampa_bar_tot', post_monitor.gampa_bar_tot[0])
# np.save(f'..//data//{filename}//c', post_monitor.c[0])
# np.save(f'..//data//{filename}//tf1', post_monitor.tf1[0])
# np.save(f'..//data//{filename}//tf2', post_monitor.tf2[0])
# np.save(f'..//data//{filename}//pp2b', post_monitor.camcana[0])
# np.save(f'..//data//{filename}//gampa_bar_e', post_monitor.gampa_bar_e[0])


import matplotlib.pyplot as plt

plt.tick_params(axis='both', which='major', labelsize=22)
plt.plot(post_monitor.t/second, post_monitor.c[0]/uM, lw=4)
plt.xlabel("Time (s)", fontsize = 28)
plt.ylabel("Concentration ($\\mu M$)", fontsize = 28)
plt.title("TBS", fontsize=32)
plt.show()

plt.plot(post_monitor.t/second, post_monitor.time_step[0])
plt.show()

# plt.subplot(2,2,1)
# plt.title("Tag 1", fontsize = 16)
# plt.plot(post_monitor.t/second, post_monitor.tag1[0], lw=2)
# plt.xlabel("Time (s)", fontsize = 16)
# plt.ylabel("Amount", fontsize=16)
# plt.subplot(2,2,2)
# plt.title("Tag 2", fontsize = 16)
# plt.plot(post_monitor.t/second, post_monitor.tag2[0], lw=2)
# plt.xlabel("Time (s)", fontsize = 16)
# plt.ylabel("Amount", fontsize=16)
# plt.subplot(2,2,3)
# plt.title("Tag 3", fontsize = 16)
# plt.plot(post_monitor.t/second, post_monitor.tag3[0], lw=2)
# plt.xlabel("Time (s)", fontsize = 16)
# plt.ylabel("Amount", fontsize=16)
# plt.subplot(2,2,4)
# plt.title("TAG", fontsize = 16)
# plt.plot(post_monitor.t/second, post_monitor.TAG[0], lw=2)
# plt.xlabel("Time (s)", fontsize = 16)
# plt.ylabel("Amount", fontsize=16)
# plt.show()
#
# plt.plot(post_monitor.t, post_monitor.gampa_bar_tot[0] / nsiemens)
# plt.show()
