from brian2.units import *
from brian2 import NeuronGroup
from brian2 import StateMonitor


class Input:
    def __init__(self, signal_type, num_of_trains, signal_start, extra_time=20):
        self.extra_time = extra_time  # Unit : ms
        self.num_of_trains = num_of_trains  # Unit : 1
        self.signal_start = signal_start  # Unit : ms
        self.signal_type = signal_type
        if self.signal_type == "LFS":
            self.condition = "signal_active and t > t_theta"
            self.train_length = 100e3  # Unit : ms
            self.intertrain_interval = 50e3  # Unit : ms
            self.delta_t = 1000  # Unit : ms
        elif self.signal_type == "HFS":
            self.condition = "signal_active and t > t_theta"
            self.train_length = 1e3  # Unit : ms
            self.intertrain_interval = 4e3  # Unit : ms
            self.delta_t = 10  # Unit : ms
        elif self.signal_type == "TBS":
            self.condition = "signal_active and abs(t - t_theta) < 0.5 * ms"
            self.intertrain_interval = 20e3  # Unit : ms
            self.delta_t = 10  # Unit : ms
            self.epoch_length = 30  # Unit : ms
            self.interepoch_interval = 200  # Unit : ms
            self.train_length = (
                10 * self.epoch_length + 9 * self.interepoch_interval
            )  # Unit : ms
        self.refresh_equations()

    def set_initial_vals(self, neuron: NeuronGroup):
        neuron.t_theta = self.signal_start * ms
        if self.signal_type == "TBS":
            neuron.t_counter = 0
            neuron.e_counter = 0
            neuron.train_start = self.signal_start * ms

    def runtime(self):
        return (
            self.signal_start
            + self.num_of_trains * (self.train_length + self.intertrain_interval)
            + self.extra_time
        ) * ms

    def refresh_equations(self):
        if self.signal_type == "LFS" or self.signal_type == "HFS":
            self.reset = f"""
                t_theta += {self.delta_t}*ms + int(t - t_theta > 2 * {self.delta_t}*ms) * {self.intertrain_interval}*ms
                """
            self.equation = f"""
                t_theta : second
                signal_active = int((((t - {self.signal_start}*ms)/ms) % ({self.intertrain_interval} + {self.train_length})) <= {self.train_length}) 
                    * int(((t - {self.signal_start}*ms)/ms) < {self.num_of_trains} * ({self.train_length} + {self.intertrain_interval}) - {self.intertrain_interval}): boolean
                """
        elif self.signal_type == "TBS":
            self.train_length = (
                10 * self.epoch_length + 9 * self.interepoch_interval
            )  # Unit : ms
            self.reset = f"""
                t_theta += {self.delta_t} * ms
                e_counter += 1
                t_counter += 1
                t_theta += int(e_counter == 4) * ({self.interepoch_interval}*ms - {self.delta_t}*ms )
                t_theta += int(t_counter == 40) * ({self.intertrain_interval}*ms - {self.interepoch_interval}*ms)
                train_start += int(t_counter == 40) * ({self.train_length}*ms + {self.intertrain_interval}*ms)
                e_counter *= int(e_counter < 4)
                t_counter *= int(t_counter < 40) 
                """
            self.equation = f"""
                t_theta : second 
                e_counter : 1
                t_counter : 1
                train_start : second
                signal_active = int(((t - train_start)/ms) % ({self.epoch_length} + {self.interepoch_interval}) <= {self.epoch_length})
                                    * int(((t - {self.signal_start}*ms)/ms) % ({self.intertrain_interval} + {self.train_length}) <= {self.train_length}) 
                                        * int(((t - {self.signal_start}*ms)/ms) < {self.num_of_trains} * ({self.train_length} + {self.intertrain_interval}) - {self.intertrain_interval}) : boolean
                """