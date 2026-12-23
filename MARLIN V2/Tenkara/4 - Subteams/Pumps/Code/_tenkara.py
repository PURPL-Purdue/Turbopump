from pint import Quantity as Q_
import numpy as np
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[1] / 'Development'))	# the saved pumps' classes are defined there
from Helpers.Serialization import LoadObject

from Pump import Pump
import Pump1D
import EmpiricalRelations

ox_pump: Pump = LoadObject('LOX_pump')
fuel_pump: Pump = LoadObject('IPA_pump')

#mdot_o_pump, torque_o_pump = o_pump_tenkara(p_o, omega)
#mdot_f_pump, torque_f_pump = f_pump_tenkara(p_f, omega)

def get_mass_flow_and_torque(pump: Pump, pressure_rise: Q_, shaft_speed: Q_) -> tuple[Q_ | None, Q_ | None]:
	"""
	Returns the mass flow rate and torque, or (None, None) if the pump can't reach the pressure rise at this shaft speed,
	or if the flow would be beyond the range of the efficiency correlation (flow-speed ratio above 2)
	"""
	if shaft_speed.m <= 0:
		return None, None

	head_rise = (pressure_rise / Pump1D.g / pump.DP.rho).to('m').m
	Q_ref = pump.DesignFlowRate * (shaft_speed / pump.DP.N_shaft)	# flow at f = 1 at this speed

	shutoff_euler_head = Pump1D.GetEulerHeadRise(pump, 0 * Q_ref, shaft_speed).m
	bep_euler_head = Pump1D.GetEulerHeadRise(pump, Q_ref, shaft_speed).m
	euler_line = np.polynomial.Polynomial([shutoff_euler_head, bep_euler_head - shutoff_euler_head])

	head = pump.DP.eta_overall * EmpiricalRelations.HydraulicEfficiency(np.polynomial.Polynomial([0, 1])) * euler_line
	f_max = 2	# the efficiency correlation has low accuracy above this
	f_peak = next(f.real for f in head.deriv().roots() if abs(f.imag) < 1e-9 and 0 < f.real < f_max)
	if not head(f_max) <= head_rise <= head(f_peak):
		return None, None

	roots = (head - head_rise).roots().real
	f = roots[(roots >= f_peak - 1e-6) & (roots <= f_max + 1e-6)].max()
	Q_flow = f * Q_ref		# actual flow rate

	mass_flow = (Q_flow * pump.DP.rho).to('kg/s')
	torque = Pump1D.GetTorque(pump, Q_flow, shaft_speed)
	return mass_flow, torque

def o_pump_tenkara(pressure_rise: Q_, shaft_speed: Q_) -> tuple[Q_ | None, Q_ | None]:
	"""
	Returns the mass flow rate and torque on the oxidizer pump for a given desired pressure-rise and shaft-speed,
	or (None, None) if they are unreachable
	"""
	return get_mass_flow_and_torque(ox_pump, pressure_rise, shaft_speed)

def f_pump_tenkara(pressure_rise: Q_, shaft_speed: Q_) -> tuple[Q_ | None, Q_ | None]:
	"""
	Returns the mass flow rate and torque on the fuel pump for a given desired pressure-rise and shaft-speed,
	or (None, None) if they are unreachable
	"""
	return get_mass_flow_and_torque(fuel_pump, pressure_rise, shaft_speed)