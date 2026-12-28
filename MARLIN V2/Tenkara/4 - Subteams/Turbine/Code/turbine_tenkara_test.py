import turbine_tenkara as tt
from pint import Quantity as Q

mdot = Q(0.1, "kg/s")
pressure = Q(500, "kPa")
rpm = Q(15000, "rpm")
omega = rpm.to("rad/s")

P_hot = tt.get_power_hot(mdot, rpm)
P_cold = tt.get_power_cold(pressure, rpm)

T_hot = tt.torque_hot_turbine(mdot, omega)
T_cold = tt.torque_cold_turbine(pressure, omega)

print(P_hot.to("hp"))
print(P_cold.to("kW"))
print(T_hot)
print(T_cold)