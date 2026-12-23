import numpy as np
from pint import Quantity as Q_
import Inducer.Inducer as Inducer
import Pump
from Pump import Propellant
from Impeller.ImpellerBladeDesign import ImpellerBladeDesign, BladeParams
import Impeller.Impeller as Impeller
from CoolProp import CoolProp as CP
import Impeller.MeridionalDesign as MeridionalDesign
import sys
from pathlib import Path
import Impeller.ImpellerCAD as ImpellerCAD
import cadquery
from cadquery.vis import show

sys.path.append(str(Path(__file__).resolve().parents[1]))	# Pumps folder, so the Inputs package imports when run directly
from Inputs import Inputs

#print(Inputs)

atm_pressure = Q_(1, 'atm').to('Pa')

basic_impeller_geometry = {
	Propellant.LOX: Impeller.InputGeometry(
		Z_blade_2 = 8,					# integer number of blades
		splitter=True,
		Beta2B = Q_(35,'deg').to('rad'),# blade angle at exit, relative to tangent
		d_1 = Q_(1.1, 'in'),				# impeller inlet tip diameter
		d_2 = Q_(2.1, 'in'),			# impeller outlet diameter
		b_2 = Q_(0.12, 'in'),			# impeller outlet height
		blade_thick = Q_(1.5, 'mm'),		# blade thickness
		d_hub=Q_(0.6, 'in'),			# hub diameter at inlet
	),

	Propellant.IPA: Impeller.InputGeometry(
		Z_blade_2 = 8,					# integer number of blades
		splitter=True,
		Beta2B = Q_(50,'deg').to('rad'),# blade angle at exit, relative to tangent
		d_1 = Q_(1.3, 'in'),			# impeller inlet tip diameter
		d_2 = Q_(2.85, 'in'),			# impeller outlet diameter
		b_2 = Q_(0.13, 'in'),			# impeller outlet height
		blade_thick = Q_(1.5, 'mm'),		# blade thickness at exit
		d_hub=Q_(0.7, 'in'),			# hub diameter at inlet
	)
}

# the inducer exit has to match the impeller inlet: d_tip = impeller d_1 and d_hub_2 = impeller d_hub
basic_inducer_geometry = {
	Propellant.LOX: Inducer.InducerInputGeometry(
		d_tip = basic_impeller_geometry[Propellant.LOX].d_1,			# inducer tip diameter (Constrained Option: 1)
		d_hub_1 = Q_(0.42, 'in'),		# hub diameter at the inducer inlet (Constrained Option: 0.591)
		d_hub_2 = basic_impeller_geometry[Propellant.LOX].d_hub,		# hub diameter at the inducer exit (Constrained Option: 0.733)
		Z_blade = 2,
		axial_length_ratio=0.52,
	),

	Propellant.IPA: Inducer.InducerInputGeometry(
		d_tip = basic_impeller_geometry[Propellant.IPA].d_1,			# inducer tip diameter (Constrained Option: 1.162)
		d_hub_1 = basic_impeller_geometry[Propellant.IPA].d_hub,		# hub diameter at the inducer inlet(Constrained Option: 0.696)
		d_hub_2 = basic_impeller_geometry[Propellant.IPA].d_hub,
		Z_blade = 2		# hub diameter at the inducer exit (Constrained Option: 0.76)
	)
}

meridional_geometry = {
	Propellant.LOX: MeridionalDesign.MeridionalGeometry(
		Z_e_factor = 1.0,				# axial length extension factor, modifying Gulich formula
		shroud_fullness=(1, 0.5),
		hub_fullness=(0.7, 0.7),
		shroud_outlet_angle=Q_(5, 'deg'),	# shroud contour angle from radial at outlet,
		shroud_flat=0.2,
	),
	Propellant.IPA: MeridionalDesign.MeridionalGeometry(
		Z_e_factor = 1.0, # TODO uhHHHH
		shroud_fullness=(1, 0.5),
		hub_fullness=(0.7, 0.7),
		shroud_outlet_angle=Q_(5, 'deg'),
		shroud_flat=0.2,
	)
}

impeller_blade_params = {
	Propellant.LOX: BladeParams(
		sj=0.2,
		lead_sweep=Q_(0, 'deg'),
		target_wrap = Q_(111, 'deg'), # cubic only
		use_cubic = False,
		le_ratio=2,
		le_ratio_splitter = 4,
		resolution=300,
		splitter_length_ratio=0.5
	),

	Propellant.IPA: BladeParams(
		sj=0.15,
		lead_sweep=Q_(-15, 'deg'),
		target_wrap = Q_(140, 'deg'),
		use_cubic = False,
		le_ratio=2,
		le_ratio_splitter = 4,
		resolution=300,
		splitter_length_ratio=0.6
	)
}

# LO2 is initially saturated at atmospheric pressure and then later pressurized
# It can be assumed that the temperature of LO2 after tank pressurization is approximately equal to the saturation temperature before pressurization
lox_temp = CP.PropsSI('T', 'P', atm_pressure.m, 'Q', 0, 'O2')
lox_vapor_pressure = Q_(CP.PropsSI('P', 'T', lox_temp, 'Q', 0, 'O2'), 'Pa')

fluid_props = {
	Propellant.LOX: dict(
		rho = Q_(1146, 'kg/m^3'),
		vapor_pressure = lox_vapor_pressure
	),

	Propellant.IPA: dict(
		rho = Q_(786, 'kg/m^3'),
		vapor_pressure = Q_(0.64, 'psi') # TODO make this procedural based on temperature
	)
}

color = {Propellant.LOX: 'blue', Propellant.IPA: 'green'}

inducer_head_rise = {Propellant.LOX:Q_(20, 'm'), Propellant.IPA: Q_(0, 'm')}#Propellant.IPA: Q_(68, 'm')}  # sized for atmospheric feed pressure

def CreatePump(propellant: Propellant):
	return Pump.Pump(
		propellant=propellant,
		design_point=Pump.PumpDesignPoint(
			eta_overall=0.45,
			feed_pressure=Inputs[propellant.name]['feed_pressure'],
			discharge_pressure=Inputs[propellant.name]['discharge_pressure'],
			mass_flow=Inputs[propellant.name]['mass_flow'],
			N_shaft=Inputs['N_shaft'],
			rho=fluid_props[propellant]['rho'],
			inlet_vapor_pressure=fluid_props[propellant]['vapor_pressure']
		),

		impeller_geometry=basic_impeller_geometry[propellant]
	)

def MakeDesign(propellant: Propellant):
	pump = CreatePump(propellant)
	print(pump.DesignHeadRise.to('m'))
	
	print(f'{propellant.name} pump specific speed (imperial): {pump.n_s:.0f}')
	print(f'{propellant.name} pump specific speed (metric): {pump.n_q:.1f}')
	print(f'{propellant.name} head coeff: {pump.Impeller.HeadCoefficient:.3f}')
	print(f'{propellant.name} flow coeff: {pump.Impeller.FlowCoefficient:.3f}')
	pump.Impeller.PlotOutletVelocities().show()

	# ----------------- PUMP 1D ANALYSIS -----------------
	import Pump1D
	Pump1D.PlotHQ(pump).show()
	
	print(f'{propellant.name} pump torque: ', Pump1D.GetTorque(pump))
	print(f'{propellant.name} NPSH_a: ', pump.NPSH_a.to('m'))
	print(f'{propellant.name} inducerless NPSH_r: ', Pump1D.GetInducerlessNPSH_r(pump))
	print('Temperature rise of fluid: ', Pump1D.GetTempRise(pump))
	print(f'{propellant.name} pump power consumption: ', Pump1D.GetPowerConsumption(pump))

	# ----------------- CREATE INDUCER ------------------
	print(f'{propellant.name} inducer minimum headrise: ', Pump1D.GetInducerHeadRequirement(pump))
	inducer_head = inducer_head_rise[propellant]
	
	print(f'{propellant.name} inducer target head:', inducer_head)
	if inducer_head.to('m').m > 5:
		pump.AddInducer(inducer_head, geometry=basic_inducer_geometry[propellant])
		print(f'{propellant.name} inducer flow coefficient: {pump.Inducer.FlowCoefficient:.4f}')
		print(f'{propellant.name} inducer NPSH_3: ', pump.Inducer.NPSH_3.to('m'))
		print(f'{propellant.name} inducer suction specific speed (imperial): {pump.Inducer.N_ss:.0f}')
		# ----------------- INDUCER RADIAL EQUILIBRIUM -----------
		from Inducer.RadialEquilibrium import InducerRadialEquilibrium
		inducer_eq = InducerRadialEquilibrium(pump.Inducer, blade_thickness=Q_(1, 'mm'))
		z = Q_(np.linspace(0, pump.Inducer.L_ax.to('m').magnitude, 200), 'm')
		beta_ms = inducer_eq.blade_angle(z)				# rms radius angle at each z
		r_ms = inducer_eq.mean_radius(z)
		lead = r_ms * np.tan(beta_ms)
		beta_tip = np.degrees(np.arctan(lead / inducer_eq.R_t))	# R_t is the tip radius in m
		beta_min = beta_tip.min()
		print(f"Min blade angle {beta_min:.2f} deg at z = {z[beta_tip.argmin()].to('mm'):.2f}")
		min_spacing = np.pi * 0.44 * np.sin(beta_min) / 2
		print(f"Min blade spacing {min_spacing:.2f} in")

		print(f"Inducer solidity: {inducer_eq.solidity:.3f}")
		#print(inducer_eq.GetOutletAngularMomentum())
		# ----------------- INDUCER CAD ------------------
		from Inducer.InducerCAD import InducerCAD
		inducer_cad = InducerCAD(inducer_eq)
		inducer_assm = inducer_cad.CreateCAD()
		inducer_cad.ShowCAD()
		#exit()
	else:
		inducer_eq = None
	
	# ----------------- MERIDIONAL DESIGN ---------------------
	pump_meridional = MeridionalDesign.MeridionalDesign(pump, meridional_geometry[propellant])
	pump_meridional.PotentialFlow.Plot()#.show()
	pump_meridional.PlotMeridional(color=color[propellant])#.show()

	# ----------------- IMPELLER BLADE DESIGN -----------------
	imp_blade_design = ImpellerBladeDesign(
		pump_meridional,
		inducer_radial_equilibrium=inducer_eq,
		blade_params=impeller_blade_params[propellant]
	)
	#imp_blade_design.ShowPlotConformalMappingFunction()
	#imp_blade_design.PlotInletTriangles(free_vortex=False).show()
	imp_blade_design.PlotBladeLines()#.show()

	# ---------------- IMPELLER CAD ------------------------
	imp_cad = ImpellerCAD.ImpellerCAD(imp_blade_design, flip_z=True, flip_theta=True if propellant == Propellant.LOX else False)
	imp_cad.Show()

	# ---------------- PUMP CAD (INDUCER + IMPELLER) -------
	
	pump_assembly = (
		cadquery.Assembly()
		.add(imp_cad.Assembly, name='impeller')
	)
	if pump.Inducer is not None:
		# The inducer is turned 180 deg about x so it flows in -z like the flipped impeller,
		# and moved so its outlet is axial_gap upstream of the impeller inlet
		axial_gap = Q_(0, 'mm')
		z_impeller_inlet = -pump_meridional.HubContour(0)[0]		# flipped
		z_inducer_inlet = (z_impeller_inlet + axial_gap + inducer_eq.inducer.L_ax).to('mm').m
		pump_assembly.add(
			inducer_assm, name='inducer', loc=cadquery.Location((0, 0, z_inducer_inlet), (1, 0, 0), 0)
			)
	show(pump_assembly)

	# Save the pump object and STEP files
	from Helpers import CAD
	from Helpers.Serialization import SaveObject
	do_save = True if input(f'Save {propellant.name} pump design? (y):\n') == 'y' else False
	if do_save:
		SaveObject(pump, f'{propellant.name}_pump')
		CAD.ExportStep(*imp_cad.NX_compound, name=f'{propellant.name}_impeller')
		if pump.Inducer is not None:
			CAD.ExportPart(inducer_assm, f'{propellant.name}_inducer')

	return pump

if __name__ == "__main__":
	MakeDesign(Propellant.LOX)
	MakeDesign(Propellant.IPA)