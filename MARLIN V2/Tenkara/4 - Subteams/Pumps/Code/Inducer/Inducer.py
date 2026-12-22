import numpy as np
from pint import Quantity as Q_
from dataclasses import dataclass

@dataclass
class InducerDesignPoint:
	Q: Q_[float]                        # volumetric flow rate
	N_shaft: Q_[float]                  # shaft speed
	H_rise: Q_[float]                   # head the inducer has to supply

@dataclass
class InducerInputGeometry:
	d_tip: Q_[float]                    # tip diameter, constant from inlet to outlet
	d_hub_2: Q_[float]                  # outlet hub diameter
	d_hub_1: Q_[float]                  # intlet hub diameter
	Z_blade: int = 2                    # number of blades
	axial_length_ratio: float = 0.6     # L_ax / d_tip

class Inducer:
	"""Constant-tip inducer whose hub tapers linearly from R_hub_1 at the inlet to R_hub_2 at the outlet over L_ax.

	FlowCoefficient is the inlet flow coefficient c_m / u_tip of this geometry. N_ss and NPSH_3 come from the sheet relations,
	with the design cavitation parameter lambda_w (the sheet uses 0.03 to 0.06) and the empirical constant lambda_c.
	"""

	def __init__(self, design_point: InducerDesignPoint, geometry: InducerInputGeometry,
				 lambda_c: float = 1.1, lambda_w: float = 0.03):
		self.DP = design_point
		self.Z_blade = geometry.Z_blade
		self.R_tip: Q_[float] = geometry.d_tip / 2
		self.R_hub_1: Q_[float] = geometry.d_hub_1 / 2 if geometry.d_hub_1 is not None else geometry.d_hub_2 / 2
		self.R_hub_2: Q_[float] = geometry.d_hub_2 / 2
		self.L_ax: Q_[float] = geometry.axial_length_ratio * geometry.d_tip

		# phi = sqrt(lambda_w / (2 (lambda_c + lambda_w)))
		brum_field_flow_coefficient: float = float(np.sqrt(lambda_w / (2 * (lambda_c + lambda_w))))
		# flow coefficient of this geometry, phi = c_m / u_tip with c_m = Q / A_1 over the inlet annulus, no blade blockage (SP-8052 eq. 8 and glossary)
		c_m = self.DP.Q / (np.pi * (self.R_tip**2 - self.R_hub_1**2))
		u_tip = self.R_tip * self.DP.N_shaft
		self.FlowCoefficient: float = (c_m / u_tip).to('dimensionless').m
		# NPSH_3 = (lambda_c c_m^2 + lambda_w w_1t^2) / 2g, with c_m = phi u_tip and w_1t^2 = c_m^2 + u_tip^2 (zero prewhirl; Gulich ch. 6).
		# At the Brumfield phi it reduces to the sheet relation N_ss = 98 / (lambda_c + lambda_w)^(1/4) sqrt((1 - rho^2) / lambda_w)
		self.NPSH_3: Q_[float] = (((lambda_c + lambda_w) * self.FlowCoefficient**2 + lambda_w) * u_tip**2 / (2 * Q_(9.81, 'm/s^2'))).to('m')
		# imperial suction specific speed N_ss = N sqrt(Q) / NPSH_3^(3/4), with N in rpm, Q in gpm, NPSH in ft
		self.N_ss: float = float(self.DP.N_shaft.to('rpm').m * np.sqrt(self.DP.Q.to('gallon/minute').m) / self.NPSH_3.to('ft').m**0.75)
