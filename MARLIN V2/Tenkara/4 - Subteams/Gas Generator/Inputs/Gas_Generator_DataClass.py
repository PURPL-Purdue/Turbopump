# Gas Generator Hardware Definition
# Last Updated: Dec 6th, 2026

from pint import Quantity as Q_

class hardware:

    # Injector Parameters
    LOx_Cda = Q_(0.00000128, 'm^2')     # Measured Cd of 0.44 w/ #68 drill bit
                                        # Last updated: Dec 1st, 2026 by Arvin Peng

    IPA_Cda = Q_(0.00000323, 'm^2')     # Measured Cd of 0.48 w/ 3/64 drill bit
                                        # Last updated: Dec 1st, 2026 by Arvin Peng

    # Film Cooling Parameters
    Film_Cda = {
        '0':  Q_(0.0000000273, 'm^2'), # Measured leakage CdA
        '7': Q_(0.000000381, 'm^2'),  # Measured Cd of 0.78
        '15': Q_(0.000000834, 'm^2'),  # Measured Cd of 0.75
        '20': Q_(0.00000120, 'm^2'),   # Assumed Cd of 0.68
        '25': Q_(0.00000166, 'm^2'),   # Measured Cd of 0.68
        '30': Q_(0.00000194, 'm^2'),   # Assumed Cd of 0.62
        '33': Q_(0.00000242, 'm^2'),   # Measured Cd of 0.60
        '40': Q_(0.00000304, 'm^2'),   # Assumed Cd of 0.57
        '45': Q_(0.00000391, 'm^2')    # Assumed Cd of 0.55
    }                                   # Last updated: Dec 1st, 2026 by Arvin Peng

    # Venturi Parameters
    LOx_venturi_throat_diam = Q_(0.001, 'm')        # Venturi throat diameter
    LOx_venturi_throat_area = Q_(0.0001, 'm^2')     # Venturi throat area
    IPA_venturi_inlet_area = Q_(0.0001, 'm^2')      # Venturi inlet area
                                                    # Last updated: Nov 15th, 2026 by Arvin Peng

    IPA_venturi_throat_diam = Q_(0.001, 'm')        # Venturi throat diameter    
    IPA_venturi_throat_area = Q_(0.0001, 'm^2')     # Venturi throat area
    IPA_venturi_inlet_area = Q_(0.0001, 'm^2')      # Venturi inlet area
                                                    # Last updated: Nov 15th, 2026 by Arvin Peng

    # Line Parameters
    LOx_line_area = Q_(1.171E-05, 'm^2')        # LOx line cross-sectional area
    LOx_line_K = Q_(3.3804, 'dimensionless')    # Estimated Darcy K-factor for TRBP assembly LOx line
                                                # Last updated: Dec 23rd, 2026 by Arvin Peng

    IPA_line_area = Q_(1.171E-05, 'm^2')        # IPA line cross-sectional area
    IPA_line_K = Q_(5.0515, 'dimensionless')    # Estimated Darcy K-factor for TRBP assembly IPA line
                                                # Last updated: Dec 23rd, 2026 by Arvin Peng

    # Stator Parameters
    Stator_Area = Q_(98, 'mm^2')   # Assumed to be the same as the throat area
                                    # Last updated: Sept 27th, 2026 by Miles Cohen

    Stator_eff_combustion_volume = Q_(0, 'm^3') # Volume of the HGM that is effectivly used for combustion.
                                                # Last updated: May 25th, 2026 by Miles Cohen

    Cstar_eff = Q_(0.7, 'dimensionless')    # Estimated C* efficiency
                                            # Last updated October 9th, 2026 by Miles Cohen

    # Combustion Chamber Hardware Definition
    Chamber_combustion_volume = Q_(0.0001393, 'm^3')    # Total volume of the combustion chamber.
                                                        # Last updated: Sept 28th, 2026 by Miles Cohen

    # Propellant Definitions
    GG_fuel_type = "Isopropanol"
    IPA_rho = Q_(785, 'kg/m^3')
    
    cp_IPA_l = Q_(0.1933, 'kJ/(mol*K)')
    h_vap_IPA = Q_(45, 'kJ/mol')
    cp_fuel_g_m = Q_(0.0001331, 'kJ/(mol*K^2)') # Linear model slope for gaseous IPA heat capacity
    cp_fuel_g_b = Q_(0.06588, 'kJ/(mol*K)') # Heat capacity intercept

    GG_ox_type = "LO2"
    LOx_rho = Q_(1141, 'kg/m^3')

    # Torch Hardware Definitions
    H2_Cda = Q_(0.000000962, 'm^2')     # Measured Cd of 0.70
                                        # Last updated: Dec 6th, 2026 by Arvin Peng

    GOx_Cda = Q_(0.000000345, 'm^2')    # Measured Cd of 0.71
                                        # Last updated: Dec 6th, 2026 by Arvin Peng

    torch_cstar_eff = Q_(0.9, 'dimensionless')  # Estimated torch C* efficiency
                                                # Last updated: May 25th, 2026 by Miles Cohen

    torch_combustion_volume = Q_(0, 'm^3')      # This is the volume of the torch that is used for combustion.
                                                # Last updated: May 25th, 2026 by Miles Cohen

    torch_throat_area = Q_(0.000007917, 'm^2')  # This is the area of the torch throat.
                                                # Last updated: Sept 28th, 2026 by Miles Cohen

    torch_eff_throat_area = Q_(0.000007917, 'm^2')  # This is the effective area of the torch throat, accounting for any losses.
                                                    # Last updated: Sept 28th, 2026 by Miles Cohen

    # Torch Propellant Definitions
    torch_fuel_type = "H2"                  # NASA CEA input for torch propellant
    H2_gamma = Q_(1.405, 'dimensionless')   # Hydrogen specific heat ratio
    H2_R = Q_(4124.2, 'J/(kg*K)')           # Hydrogen specific gas constant (R/M)

    torch_ox_type = "O2"                    # NASA CEA input for torch oxidizer
    GOx_gamma = Q_(1.395, 'dimensionless')  # Gaseous oxygen specific heat ratio
    GOx_R = Q_(259.84, 'J/(kg*K)')          # Oxygen specific gas constant (R/M)
        