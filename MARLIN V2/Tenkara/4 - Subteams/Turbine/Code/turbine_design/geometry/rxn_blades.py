"""
For reaction geometries in transonic range based on my stuff from my ME 533 project

"""
from .bezier_helpers import (
    unit_tangent, get_intersect, 
    rotate_vec, bez_eval, 
    signed_curvature, 
    bez2, bez3, 
    bez2_curvature, bez3_curvature, 
    three_pt_arc
)
import numpy as np
from scipy.optimize import minimize

class AirfoilCircLE:
    def __init__(self, le_radius=0.03, te_radius=0.012, le_wedge=20.0, te_wedge=4.0,
                 beta_in=25.0, beta_out=-62.0, stagger=-20.0,
                 pitch=0.80, chord=1.0, epsilon=8.0, throat=None, n_points=200,
                 t1=0.1, t2=0.1, t3=0.1, t4=0.1):
        self.le_radius = le_radius
        self.te_radius = te_radius
        self.le_wedge = le_wedge
        self.te_wedge = te_wedge
        self.beta_in = beta_in
        self.beta_out = beta_out
        self.stagger = stagger
        self.pitch = pitch
        self.chord = chord
        self.epsilon = epsilon
        if throat is None:
            self.throat = self.pitch * np.cos(np.radians(self.beta_out))
        else:
            self.throat = throat

        self.n_points = int(n_points)
        self.t_manual = np.array([t1, t2, t3, t4])

        self.x_upper = self.y_upper = self.x_lower = self.y_lower = None
        self.ctrl = {}
        self.info = {}
        self.res = None
        self._curvatures = {}

    def create_anchors(self):
        """
        Create Anchord Points for Blade
        """
        camber_le_tangent = unit_tangent(self.beta_in)
        camber_te_tangent = unit_tangent(self.beta_out)
        throat_tangent = unit_tangent(self.beta_out + self.epsilon)
        throat_normal = rotate_vec(camber_te_tangent, -90.0) # not normal of throat but vector from te to throat
        pitch_vec = np.array([0.0, self.pitch])
        le_upper_normal = rotate_vec(camber_le_tangent, 90.0 + self.le_wedge)
        le_lower_normal = rotate_vec(camber_le_tangent, -90.0 - self.le_wedge)
        te_upper_normal = rotate_vec(camber_te_tangent, 90.0 - self.te_wedge)
        te_lower_normal = rotate_vec(camber_te_tangent, -90.0 + self.te_wedge)
        le_upper_tangent = rotate_vec(camber_le_tangent, self.le_wedge)
        le_lower_tangent = rotate_vec(camber_le_tangent, -self.le_wedge)
        te_upper_tangent = rotate_vec(camber_te_tangent, -self.te_wedge)
        te_lower_tangent = rotate_vec(camber_te_tangent, self.te_wedge)

        self.ctrl['le'] = np.array([0.0, 0.0])
        self.ctrl['te'] = np.array([self.chord * np.cos(np.radians(self.stagger)), self.chord * np.sin(np.radians(self.stagger))])

        self.ctrl['le_circ_center'] = self.ctrl['le'] + self.le_radius * camber_le_tangent
        self.ctrl['te_circ_center'] = self.ctrl['te'] - self.te_radius * camber_te_tangent

        self.ctrl['le_upper_bezier1_start'] = self.ctrl['le_circ_center'] + self.le_radius * le_upper_normal
        self.ctrl['le_lower_bezier_start'] = self.ctrl['le_circ_center'] + self.le_radius * le_lower_normal

        self.ctrl['te_upper_bezier2_end'] = self.ctrl['te_circ_center'] + self.te_radius * te_upper_normal
        self.ctrl['te_lower_bezier_end'] = self.ctrl['te_circ_center'] + self.te_radius * te_lower_normal

        self.ctrl['throat'] = self.ctrl['te_circ_center'] + pitch_vec + self.throat * throat_normal
        self.ctrl['le_upper_bezier1_ctrl'] = get_intersect(le_upper_tangent, throat_tangent, self.ctrl['le_upper_bezier1_start'], self.ctrl['throat'])

        self.ctrl['camber_le_tangent'] = camber_le_tangent
        self.ctrl['camber_te_tangent'] = camber_te_tangent
        self.ctrl['throat_tangent'] = throat_tangent
        self.ctrl['throat_normal'] = throat_normal
        self.ctrl['pitch_vec'] = pitch_vec
        self.ctrl['le_upper_tangent'] = le_upper_tangent
        self.ctrl['le_lower_tangent'] = le_lower_tangent
        self.ctrl['te_upper_tangent'] = te_upper_tangent
        self.ctrl['te_lower_tangent'] = te_lower_tangent


    def _build_surface(self, x_opt):
        t1, t2, t3, t4 = x_opt * self.chord

        P1 = self.ctrl['le']
        P2 = self.ctrl['le_upper_bezier1_start']
        P3 = self.ctrl['le_upper_bezier1_ctrl']
        P4 = self.ctrl['throat']
        P5 = self.ctrl['throat'] + self.ctrl['throat_tangent'] * t1
        P6 = self.ctrl['te_upper_bezier2_end'] - self.ctrl['te_upper_tangent'] * t2
        P7 = self.ctrl['te_upper_bezier2_end']
        P8 = self.ctrl['te']
        P9 = self.ctrl['te_lower_bezier_end']
        P10 = self.ctrl['te_lower_bezier_end'] - self.ctrl['te_lower_tangent'] * t3
        P11 = self.ctrl['le_lower_bezier_start'] + self.ctrl['le_lower_tangent'] * t4
        P12 = self.ctrl['le_lower_bezier_start']

        self.ctrl['P5'] = P5
        self.ctrl['P6'] = P6    
        self.ctrl['P10'] = P10
        self.ctrl['P11'] = P11

        self.info['control_points'] = [P1, P2, P3, P4, P5, P6, P7, P8, P9, P10, P11, P12]
        # print("Control Points:")
        # for i, P in enumerate(self.info['control_points']):
        #     print(f"P{i+1}: {P}")

        # num points for segment
        n_circ1 = np.floor(self.n_points / 4 * 0.1).astype(int)
        n_circ2 = n_circ1
        n_bez1 = np.floor(self.n_points / 4).astype(int) - n_circ1
        n_bez2 = np.floor(self.n_points / 4).astype(int) - n_circ2
        n_circ3 = n_circ1
        n_circ4 = n_circ2
        n_bez3 = self.n_points - (n_circ1 + n_circ2 + n_bez1 + n_bez2 + n_circ3 + n_circ4)

        # surfaces
        circ1 = three_pt_arc(P1, P2, self.ctrl['le_circ_center'], n_circ1 + 1, cw=True)[:-1]
        ubez1 = bez2(np.array([P2, P3, P4]), np.linspace(0, 1, n_bez1))
        ubez2 = bez3(np.array([P4, P5, P6, P7]), np.linspace(0, 1, n_bez2))
        circ2 = three_pt_arc(P7, P8, self.ctrl['te_circ_center'], n_circ2 + 1, cw=True)[1:]
        circ3 = three_pt_arc(P8, P9, self.ctrl['te_circ_center'], n_circ3 + 1, cw=True)[:-1]
        lbez1 = bez3(np.array([P9, P10, P11, P12]), np.linspace(0, 1, n_bez3))
        circ4 = three_pt_arc(P12, P1, self.ctrl['le_circ_center'], n_circ4 + 1, cw=True)[1:]

        x_upper = np.concatenate([circ1[:, 0], ubez1[:, 0], ubez2[:, 0], circ2[:, 0]])
        y_upper = np.concatenate([circ1[:, 1], ubez1[:, 1], ubez2[:, 1], circ2[:, 1]])
        x_lower = np.concatenate([circ3[:, 0], lbez1[:, 0], circ4[:, 0]])
        y_lower = np.concatenate([circ3[:, 1], lbez1[:, 1], circ4[:, 1]])

        # reverse lower surface to start at leading edge
        x_lower = x_lower[::-1]
        y_lower = y_lower[::-1]
        
        # calculate curvatures
        self._curvatures = {
            "circ1": np.ones(n_circ1) / self.le_radius,
            "circ2": np.ones(n_circ2) / self.te_radius,
            "circ3": np.ones(n_circ3) / self.te_radius,
            "circ4": np.ones(n_circ4) / self.le_radius,
            "ubez1": bez2_curvature(np.array([P2, P3, P4]), np.linspace(0, 1, n_bez1)),
            "ubez2": bez3_curvature(np.array([P4, P5, P6, P7]), np.linspace(0, 1, n_bez2)),
            "lbez1": bez3_curvature(np.array([P9, P10, P11, P12]), np.linspace(0, 1, n_bez3)),
        }

        return x_upper, y_upper, x_lower, y_lower


    def build_blade(self, x0=None):
        if x0 is None:
            x0 = np.array([0.1, 0.1, 0.1, 0.1])
        self.create_anchors()
        res = minimize(lambda x: self._objective(x), x0, bounds=[(0.01, 0.5)])
        self.x_upper, self.y_upper, self.x_lower, self.y_lower = self._build_surface(res.x)
        self.res = res
        self.info['opt_cost'] = res.fun
        self.info['opt_iters'] = res.nit
        return [self.x_upper, self.y_upper, self.x_lower, self.y_lower]

    def build_blade_manual(self):
        self.create_anchors()
        self.x_upper, self.y_upper, self.x_lower, self.y_lower = self._build_surface(self.t_manual)
        self.res = None
        self.info['opt_cost'] = 0.0
        self.info['opt_iters'] = 0
        return [self.x_upper, self.y_upper, self.x_lower, self.y_lower]
        
    def calculate_curvature(self, x, y):
        dx = np.gradient(x)
        dy = np.gradient(y)

        ddx = np.gradient(dx)
        ddy = np.gradient(dy)

        numerator = np.abs(dx * ddy - dy * ddx)
        denominator = (dx**2 + dy**2) ** 1.5

        # in case duplicate pts, ignore divide by zero
        curvature = np.divide(
            numerator,
            denominator,
            out=np.zeros_like(numerator),
            where=denominator != 0,
        )
        return curvature

    def _objective(self, x):
        x_upper, y_upper, x_lower, y_lower = self._build_surface(x)

        # curvature_upper = self.calculate_curvature(x_upper, y_upper)
        # curvature_lower = self.calculate_curvature(x_lower, y_lower)

        curvature_upper = np.concatenate([
            self._curvatures['circ1'],
            self._curvatures['ubez1'],
            self._curvatures['ubez2'],
            self._curvatures['circ2']
        ])
        curvature_lower = np.concatenate([
            self._curvatures['circ4'],
            self._curvatures['lbez1'],
            self._curvatures['circ3']
        ])
        curvature_lower = curvature_lower[::-1]  # reverse lower curvature to match order of points

        ds_upper = np.sqrt(np.gradient(x_upper)**2 + np.gradient(y_upper)**2)
        ds_lower = np.sqrt(np.gradient(x_lower)**2 + np.gradient(y_lower)**2)

        dk_upper = np.gradient(curvature_upper)
        dk_lower = np.gradient(curvature_lower)

        dk_ds_upper = dk_upper / ds_upper
        dk_ds_lower = dk_lower / ds_lower

        cost = np.sum(dk_ds_upper**2 * ds_upper) + np.sum(dk_ds_lower**2 * ds_lower)

        return cost



class AirfoilBezLE:
    def __init__(self, 
                 le_wedge=20.0, te_wedge=4.0,
                 le_t1=1.0, le_t2=3.0,
                 te_t1=0.5, te_t2=1.5,
                 beta_in=25.0, beta_out=-62.0, stagger=-20.0,
                 pitch=0.80, chord=1.0, epsilon=8.0, throat=None, n_points=200,
                 t1=0.1, t2=0.1, t3=0.1, t4=0.1):
        self.le_wedge = le_wedge
        self.te_wedge = te_wedge
        self.le_t1 = le_t1
        self.le_t2 = le_t2
        self.te_t1 = te_t1
        self.te_t2 = te_t2
        self.beta_in = beta_in
        self.beta_out = beta_out
        self.stagger = stagger
        self.pitch = pitch
        self.chord = chord
        self.epsilon = epsilon
        if throat is None:
            self.throat = self.pitch * np.cos(np.radians(self.beta_out))
        else:
            self.throat = throat
        self.t_manual = np.array([t1, t2, t3, t4])

        self.n_points = int(n_points)

        self.x_upper = self.y_upper = self.x_lower = self.y_lower = None
        self.ctrl = {}
        self.info = {}
        self.res = None
        self._curvatures = {}

    def create_anchors(self):
        """
        Create Anchord Points for Blade
        """
        camber_le_tangent = unit_tangent(self.beta_in)
        camber_le_normal = rotate_vec(camber_le_tangent, 90.0)
        camber_te_tangent = unit_tangent(self.beta_out)
        camber_te_normal = rotate_vec(camber_te_tangent, 90.0)
        throat_tangent = unit_tangent(self.beta_out + self.epsilon)
        throat_normal = rotate_vec(camber_te_tangent, -90.0) # not normal of throat but vector from te to throat
        pitch_vec = np.array([0.0, self.pitch])
        le_upper_tangent = rotate_vec(camber_le_tangent, self.le_wedge)
        le_lower_tangent = rotate_vec(camber_le_tangent, -self.le_wedge)
        te_upper_tangent = rotate_vec(camber_te_tangent, -self.te_wedge)
        te_lower_tangent = rotate_vec(camber_te_tangent, self.te_wedge)

        self.ctrl['le'] = np.array([0.0, 0.0])
        self.ctrl['te'] = np.array([self.chord * np.cos(np.radians(self.stagger)), self.chord * np.sin(np.radians(self.stagger))])

        self.ctrl['te_upper_neighbor'] = self.ctrl['te'] + pitch_vec
        self.ctrl['throat'] = self.ctrl['te_upper_neighbor'] + self.throat * throat_normal

        self.ctrl['P0'] = self.ctrl['le']
        self.ctrl['P1'] = self.ctrl['le'] + camber_le_normal * self.le_t1
        l1 = 0.5 * (self.le_t2 - self.le_t1) / np.sin(np.radians(self.le_wedge))
        self.ctrl['P2'] = self.ctrl['P1'] + le_upper_tangent * l1
        # self.ctrl['P5'] = self.ctrl['throat']
        
        self.ctrl['P7'] = self.ctrl['te'] + camber_te_normal * self.te_t1
        l2 = 0.5 * (self.te_t2 - self.te_t1) / np.sin(np.radians(self.te_wedge))
        self.ctrl['P6'] = self.ctrl['P7'] - te_upper_tangent * l2
        self.ctrl['P5'] = get_intersect(throat_normal, -te_upper_tangent, self.ctrl['te_upper_neighbor'], self.ctrl['P6'])
        
        self.ctrl['P8'] = self.ctrl['te']
        self.ctrl['P9'] = self.ctrl['te'] - camber_te_normal * self.te_t1
        self.ctrl['P10'] = self.ctrl['P9'] - te_lower_tangent * l2
        self.ctrl['P14'] = self.ctrl['le'] - camber_le_normal * self.le_t1
        self.ctrl['P13'] = self.ctrl['P14'] + le_lower_tangent * l1

        self.ctrl['camber_le_tangent'] = camber_le_tangent
        self.ctrl['camber_le_normal'] = camber_le_normal
        self.ctrl['camber_te_tangent'] = camber_te_tangent
        self.ctrl['camber_te_normal'] = camber_te_normal
        self.ctrl['throat_tangent'] = throat_tangent
        self.ctrl['throat_normal'] = throat_normal
        self.ctrl['pitch_vec'] = pitch_vec
        self.ctrl['le_upper_tangent'] = le_upper_tangent
        self.ctrl['le_lower_tangent'] = le_lower_tangent
        self.ctrl['te_upper_tangent'] = te_upper_tangent
        self.ctrl['te_lower_tangent'] = te_lower_tangent


    def _build_surface(self, x_opt):
        t1, t2, t3, t4 = x_opt * self.chord

        P0 = self.ctrl['P0']
        P1 = self.ctrl['P1']
        P2 = self.ctrl['P2']
        P3 = P2 + self.ctrl['le_upper_tangent'] * t1
        P4 = self.ctrl['P5'] - self.ctrl['te_upper_tangent'] * t2
        P5 = self.ctrl['P5']
        P6 = self.ctrl['P6'] 
        P7 = self.ctrl['P7']
        P8 = self.ctrl['P8']
        P9 = self.ctrl['P9']
        P10 = self.ctrl['P10']
        P11 = P10 - self.ctrl['te_lower_tangent'] * t3
        P12 = self.ctrl['P13'] + self.ctrl['le_lower_tangent'] * t4
        P13 = self.ctrl['P13']
        P14 = self.ctrl['P14']

        self.ctrl['P3'] = P3
        self.ctrl['P4'] = P4
        self.ctrl['P11'] = P11
        self.ctrl['P12'] = P12

        self.info['control_points'] = [P0, P1, P2, P3, P4, P5, P6, P7, P8, P9, P10, P11, P12, P13, P14]
        # print("Control Points:")
        # for i, P in enumerate(self.info['control_points']):
        #     print(f"P{i+1}: {P}")

        # num points for segment
        n_seg1 = np.floor(self.n_points / 4 / 4).astype(int) # upper LE
        n_seg2 = np.floor(self.n_points / 4).astype(int) # upper arc1
        n_seg3 = np.floor(self.n_points / 4).astype(int) # upper line
        n_seg4 = n_seg1 # upper TE
        n_seg5 = n_seg4 # lower TE
        n_seg6 = np.floor(self.n_points / 4).astype(int) # lower arc
        n_seg7 = self.n_points - sum([n_seg1, n_seg2, n_seg3, n_seg4, n_seg5, n_seg6]) # lower LE

        # surfaces
        ubez1, udbez1, uddbez1 = bez_eval(np.array([P0, P1, P2]), np.linspace(0, 1, n_seg1))
        ubez2, udbez2, uddbez2 = bez_eval(np.array([P2, P3, P4, P5]), np.linspace(0, 1, n_seg2))
        uline, udline, uddline = bez_eval(np.array([P5, P6]), np.linspace(0, 1, n_seg3))
        ubez3, udbez3, uddbez3 = bez_eval(np.array([P6, P7, P8]), np.linspace(0, 1, n_seg4))
        lbez1, ldbez1, lddbez1 = bez_eval(np.array([P8, P9, P10]), np.linspace(0, 1, n_seg5))
        lbez2, ldbez2, lddbez2 = bez_eval(np.array([P10, P11, P12, P13]), np.linspace(0, 1, n_seg6))
        lbez3, ldbez3, lddbez3 = bez_eval(np.array([P13, P14, P0]), np.linspace(0, 1, n_seg7))


        x_upper = np.concatenate([ubez1[:, 0], ubez2[:, 0], uline[:, 0], ubez3[:, 0]])
        y_upper = np.concatenate([ubez1[:, 1], ubez2[:, 1], uline[:, 1], ubez3[:, 1]])
        x_lower = np.concatenate([lbez1[:, 0], lbez2[:, 0], lbez3[:, 0]])
        y_lower = np.concatenate([lbez1[:, 1], lbez2[:, 1], lbez3[:, 1]])

        # reverse lower surface to start at leading edge
        x_lower = x_lower[::-1]
        y_lower = y_lower[::-1]
        
        # calculate curvatures
        self._curvatures = {
            "k_upper": np.concatenate([signed_curvature(udbez1, uddbez1), signed_curvature(udbez2, uddbez2), signed_curvature(udline, uddline), signed_curvature(udbez3, uddbez3)]),
            "k_lower": np.concatenate([signed_curvature(ldbez1, lddbez1), signed_curvature(ldbez2, lddbez2), signed_curvature(ldbez3, lddbez3)])[::-1]  # reverse to match lower surface order
        }

        return x_upper, y_upper, x_lower, y_lower


    def build_blade(self, x0=None):
        if x0 is None:
            x0 = self.t_manual
        self.create_anchors()
        res = minimize(lambda x: self._objective(x), x0, bounds=[(0, 1.0)])
        self.x_upper, self.y_upper, self.x_lower, self.y_lower = self._build_surface(res.x)
        self.res = res
        self.info['opt_cost'] = res.fun
        self.info['opt_iters'] = res.nit
        return [self.x_upper, self.y_upper, self.x_lower, self.y_lower]

    def build_blade_manual(self):
        self.create_anchors()
        self.x_upper, self.y_upper, self.x_lower, self.y_lower = self._build_surface(self.t_manual)
        self.res = None
        self.info['opt_cost'] = 0.0
        self.info['opt_iters'] = 0
        return [self.x_upper, self.y_upper, self.x_lower, self.y_lower]
        
    def calculate_curvature(self, x, y):
        dx = np.gradient(x)
        dy = np.gradient(y)

        ddx = np.gradient(dx)
        ddy = np.gradient(dy)

        numerator = np.abs(dx * ddy - dy * ddx)
        denominator = (dx**2 + dy**2) ** 1.5

        # in case duplicate pts, ignore divide by zero
        curvature = np.divide(
            numerator,
            denominator,
            out=np.zeros_like(numerator),
            where=denominator != 0,
        )
        return curvature

    def _objective(self, x):
        x_upper, y_upper, x_lower, y_lower = self._build_surface(x)

        ds_upper = np.sqrt(np.gradient(x_upper)**2 + np.gradient(y_upper)**2)
        ds_lower = np.sqrt(np.gradient(x_lower)**2 + np.gradient(y_lower)**2)

        dk_upper = np.gradient(self._curvatures['k_upper'])
        dk_lower = np.gradient(self._curvatures['k_lower'])

        dk_ds_upper = dk_upper / ds_upper
        dk_ds_lower = dk_lower / ds_lower
        dk_ds_upper = np.nan_to_num(dk_ds_upper, nan=0.0)
        dk_ds_lower = np.nan_to_num(dk_ds_lower, nan=0.0)

        cost = np.sum(dk_ds_upper**2 * ds_upper) + np.sum(dk_ds_lower**2 * ds_lower)

        return cost