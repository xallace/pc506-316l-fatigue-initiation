import os
"""
PC-506 Prototype (v2): Substructure-Sensitive Crystal Plasticity with
Stress-Dependent Cross-Slip Annihilation y_c(tau) for AISI 316L (EN 1.4404).

Upgrades from v1:
- Replaces constant dipole annihilation distance y_c with an Essmann-Mughrabi
  stress-activated cross-slip annihilation law y_c(tau) (20-65 nm range),
  preventing unphysical vein over-hardening in Lo-Hi sequences while preserving
  PSB memory in Hi-Lo and Type-II residual stress effects under overloads/underloads.
- Adds a sensitivity sweep over cross-slip annihilation strength beta_cs and
  two-step cycle-ratio splits (n1/N1 = 0.2, 0.4, 0.6, 0.8) benchmarked against
  published AISI 316L two-step fatigue regions (zero spectrum refitting).
"""

import json
import math
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# 1. Crystallography & Cubic Anisotropic Elasticity (AISI 316L, RT)
# ---------------------------------------------------------------------------

def build_fcc_slip_systems():
    planes = np.array([
        [1, 1, 1],
        [1, 1, -1],
        [1, -1, 1],
        [-1, 1, 1],
    ], dtype=float) / math.sqrt(3.0)

    dirs_per_plane = [
        [[0, 1, -1], [1, 0, -1], [1, -1, 0]],
        [[0, 1, 1], [1, 0, 1], [1, -1, 0]],
        [[0, 1, 1], [1, 0, -1], [1, 1, 0]],
        [[0, 1, -1], [1, 0, 1], [1, 1, 0]],
    ]

    normals, slip_dirs = [], []
    for p, dlist in zip(planes, dirs_per_plane):
        for d in dlist:
            dv = np.array(d, dtype=float) / math.sqrt(2.0)
            normals.append(p)
            slip_dirs.append(dv)
    return np.array(normals), np.array(slip_dirs)


def random_rotation_matrices(n_grains, rng):
    u1 = rng.random(n_grains)
    u2 = rng.random(n_grains) * 2.0 * np.pi
    u3 = rng.random(n_grains) * 2.0 * np.pi
    q0 = np.sqrt(1.0 - u1) * np.sin(u2)
    q1 = np.sqrt(1.0 - u1) * np.cos(u2)
    q2 = np.sqrt(u1) * np.sin(u3)
    q3 = np.sqrt(u1) * np.cos(u3)

    R = np.empty((n_grains, 3, 3))
    R[:, 0, 0] = 1 - 2 * (q2**2 + q3**2)
    R[:, 0, 1] = 2 * (q1 * q2 - q0 * q3)
    R[:, 0, 2] = 2 * (q1 * q3 + q0 * q2)
    R[:, 1, 0] = 2 * (q1 * q2 + q0 * q3)
    R[:, 1, 1] = 1 - 2 * (q1**2 + q3**2)
    R[:, 1, 2] = 2 * (q2 * q3 - q0 * q1)
    R[:, 2, 0] = 2 * (q1 * q3 - q0 * q2)
    R[:, 2, 1] = 2 * (q2 * q3 + q0 * q1)
    R[:, 2, 2] = 1 - 2 * (q1**2 + q2**2)
    return R


def directional_youngs_modulus(R, C11=207e3, C12=133e3, C44=117e3):
    S11 = (C11 + C12) / ((C11 - C12) * (C11 + 2 * C12))
    S12 = -C12 / ((C11 - C12) * (C11 + 2 * C12))
    S44 = 1.0 / C44
    d = R[:, 0, :]
    d1, d2, d3 = d[:, 0], d[:, 1], d[:, 2]
    inv_E = S11 - 2.0 * (S11 - S12 - 0.5 * S44) * (d1**2 * d2**2 + d2**2 * d3**2 + d3**2 * d1**2)
    return 1.0 / inv_E


def build_polycrystal(n_grains=120, seed=2026, mean_d_um=45.0, sigma_ln_d=0.35):
    rng = np.random.default_rng(seed)
    n_c, s_c = build_fcc_slip_systems()
    R = random_rotation_matrices(n_grains, rng)

    n_s = np.einsum("gij,sj->gsi", R, n_c)
    s_s = np.einsum("gij,sj->gsi", R, s_c)

    P = 0.5 * (np.einsum("gsi,gsj->gsij", s_s, n_s) + np.einsum("gsi,gsj->gsij", n_s, s_s))
    N = np.einsum("gsi,gsj->gsij", n_s, n_s)

    C11, C12, C44 = 207e3, 133e3, 117e3
    K = (C11 + 2 * C12) / 3.0
    Gv = (C11 - C12 + 3 * C44) / 5.0
    Gr = 5 * (C11 - C12) * C44 / (4 * C44 + 3 * (C11 - C12))
    G_vrh = 0.5 * (Gv + Gr)
    E_vrh = 9 * K * G_vrh / (3 * K + G_vrh)
    nu_vrh = (3 * K - 2 * G_vrh) / (2 * (3 * K + G_vrh))

    E_dir = directional_youngs_modulus(R, C11, C12, C44)
    beta_el = 2.0 * (4.0 - 5.0 * nu_vrh) / (15.0 * (1.0 - nu_vrh))
    A_el = E_dir / ((1.0 - beta_el) * E_vrh + beta_el * E_dir)
    A_el = A_el / np.mean(A_el)

    mu_ln = math.log(mean_d_um * 1e-6) - 0.5 * sigma_ln_d**2
    d_grain = rng.lognormal(mean=mu_ln, sigma=sigma_ln_d, size=n_grains)
    k_micro = rng.lognormal(mean=-0.5 * 0.05**2, sigma=0.05, size=n_grains)

    return {
        "n_grains": n_grains,
        "R": R,
        "P": P,
        "N": N,
        "P11": P[:, :, 0, 0],
        "N11": N[:, :, 0, 0],
        "A_el": A_el,
        "d_grain": d_grain,
        "k_micro": k_micro,
        "E_vrh": E_vrh,
        "G_vrh": G_vrh,
        "nu_vrh": nu_vrh,
    }


# ---------------------------------------------------------------------------
# 2. Substructure-Sensitive CP with Stress-Dependent Cross-Slip y_c(tau)
# ---------------------------------------------------------------------------

def default_316l_params():
    """
    Physically grounded parameter set for solution-annealed AISI 316L (EN 1.4404),
    including Essmann-Mughrabi stress-dependent cross-slip annihilation y_c(tau).
    """
    return {
        # Crystallographic & dislocation constants
        "b": 2.5e-10,            # Burgers vector [m]
        "mu": 73.9e3,            # VRH shear modulus [MPa]
        "alpha_taylor": 0.30,    # Taylor forest-hardening coefficient
        "k_hp": 0.20,            # Hall-Petch barrier [MPa * m^0.5]
        "tau_0": 52.0,           # Lattice friction + solid-solution CRSS [MPa]
        "rho_0": 1.0e12,         # Initial annealed dislocation density [m^-2]

        # Kocks-Mecking storage & Essmann-Mughrabi stress-dependent cross-slip annihilation
        "K_f": 28.0,             # Forest mean-free-path constant
        "y_c0": 2.6e-8,          # Baseline cyclic screw-dipole annihilation distance (26 nm) [m]
        "y_c_max": 7.0e-8,       # High-stress cross-slip annihilation cap (70 nm) [m]
        "tau_cs": 105.0,          # Cross-slip onset RSS [MPa]
        "tau_cs_scale": 45.0,    # Cross-slip activation stress scale [MPa]
        "beta_cs": 0.20,          # Stress-activated cross-slip annihilation multiplier
        "c_sweep": 1.2,          # Rate of PSB-channel dipole sweep-out when phi_psb grows

        # Dislocation substructure length scale d_struct (Holt/Mughrabi similitude)
        "d_struct_0": 1.5e-6,    # Initial vein spacing [m]
        "K_sim": 10.0,           # Similitude constant d_eq = K_sim * mu * b / tau
        "d_struct_min": 0.25e-6, # Minimum dislocation cell/wall spacing [m]
        "d_struct_max": 2.0e-6,  # Maximum vein spacing [m]
        "c_refine": 8.0,         # Fast substructure refinement under overload/high slip
        "c_recover": 0.30,       # Slow substructure recovery on load drop

        # PSB localization state phi_psb in [0, 1]
        "tau_psb_nuc": 106.0,    # Local RSS threshold to nucleate PSB channels [MPa]
        "delta_tau_psb": 20.0,   # Glide-barrier reduction inside mature PSB [MPa]
        "c_psb_grow": 16.0,      # Rate of PSB maturity growth with slip
        "c_psb_heal": 0.015,     # Very slow PSB healing below threshold (strong memory)

        # Nonlinear kinematic back-stress (Armstrong-Frederick)
        "c_chi": 2600.0,         # Kinematic hardening modulus [MPa]
        "d_chi": 70.0,           # Dynamic recall rate

        # Viscoplastic flow rule
        "gamma_dot_0": 2.5e-3,   # Reference shear rate [1/s]
        "m_rate": 10.0,          # Rate-sensitivity exponent

        # Berveiller-Zaoui Type-II intergranular residual stress stiffness
        "H_bz": 22000.0,         # Elastoplastic accommodation stiffness [MPa]

        # Path-integrated stored dislocation energy initiation criterion (a_th = 50 um)
        "a_th": 50.0e-6,         # Small-crack initiation threshold [m]
        "xi_stored": 0.05,       # Stored fraction of plastic work
        "p_irr_min": 0.03,       # Slip irreversibility in vein matrix (phi_psb = 0)
        "p_irr_max": 0.24,       # Slip irreversibility in mature PSB (phi_psb = 1)
        "k_normal": 0.65,        # Tensile normal-stress opening sensitivity
        "sigma_y_ref": 230.0,    # Reference macroscopic yield stress [MPa]
        "G_c": 260.0,            # Critical stored energy per unit area [J/m^2]
    }


class CrystalPlasticity316L:
    """Vectorized 3D FCC substructure-sensitive crystal plasticity & initiation solver."""

    def __init__(self, poly, params=None):
        self.poly = poly
        self.p = default_316l_params() if params is None else dict(params)
        self.G = poly["n_grains"]
        self.S = 12
        self.reset()

    def reset(self):
        G, S = self.G, self.S
        p = self.p
        self.rho = np.full((G, S), p["rho_0"], dtype=float)
        self.d_struct = np.full((G, S), p["d_struct_0"], dtype=float)
        self.phi_psb = np.zeros((G, S), dtype=float)
        self.chi = np.zeros((G, S), dtype=float)
        self.eps_p = np.zeros((G, 3, 3), dtype=float)
        self.G_acc = np.zeros((G, S), dtype=float)
        self.init_cycle = np.full(G, np.nan, dtype=float)
        self.cycle_count = 0.0
        self.tau_hp = p["k_hp"] / np.sqrt(self.poly["d_grain"])[:, None]
        self.band_len = np.sqrt(self.poly["d_grain"] * p["a_th"])[:, None]

    def _grain_stress(self, sigma_macro):
        eps_p_bar = np.mean(self.eps_p, axis=0, keepdims=True)
        sigma_res = -self.p["H_bz"] * (self.eps_p - eps_p_bar)
        sigma_g = sigma_res.copy()
        sigma_g[:, 0, 0] += self.poly["A_el"] * self.poly["k_micro"] * sigma_macro
        return sigma_g

    def _slip_resistance(self):
        p = self.p
        rho_tot = np.sum(self.rho, axis=1, keepdims=True)
        tau_forest = p["alpha_taylor"] * p["mu"] * p["b"] * np.sqrt(rho_tot)
        tau_sub = 0.25 * p["mu"] * p["b"] / self.d_struct
        tau_soft = p["delta_tau_psb"] * self.phi_psb
        return np.maximum(p["tau_0"] + self.tau_hp + tau_forest + tau_sub - tau_soft, 25.0)

    def _cross_slip_annihilation_distance(self, tau_abs):
        """
        Stress-dependent Essmann-Mughrabi cross-slip dipole annihilation distance y_c(tau).
        Higher resolved shear stress constricts stacking faults in FCC 316L, increasing
        cross-slip annihilation from baseline y_c0 up to y_c_max (~50-70 nm).
        """
        p = self.p
        over = np.maximum(tau_abs - p["tau_cs"], 0.0) / p["tau_cs_scale"]
        y_c = p["y_c0"] * (1.0 + p["beta_cs"] * (over ** 2))
        return np.minimum(y_c, p["y_c_max"])

    def step_substep(self, sigma_macro, dt):
        p = self.p
        sigma_g = self._grain_stress(sigma_macro)
        tau = np.einsum("gij,gsij->gs", sigma_g, self.poly["P"])
        sigma_n = np.einsum("gij,gsij->gs", sigma_g, self.poly["N"])

        tau_c = self._slip_resistance()
        tau_eff = tau - self.chi
        ratio_capped = np.minimum(np.abs(tau_eff) / tau_c, 2.4)
        gamma_dot = p["gamma_dot_0"] * (ratio_capped ** p["m_rate"]) * np.sign(tau_eff)
        dgamma = np.clip(gamma_dot * dt, -4.0e-3, 4.0e-3)
        abs_dg = np.abs(dgamma)
        tau_abs = np.abs(tau)

        # 1. Plastic strain update (drives Type-II intergranular residual stress)
        self.eps_p += np.einsum("gs,gsij->gij", dgamma, self.poly["P"])

        # 2. Dislocation density with stress-dependent cross-slip annihilation y_c(tau)
        rho_tot = np.sum(self.rho, axis=1, keepdims=True)
        inv_l = 1.0 / self.poly["d_grain"][:, None] + 1.0 / self.d_struct + np.sqrt(rho_tot) / p["K_f"]
        y_c_tau = self._cross_slip_annihilation_distance(tau_abs)
        # Additional dynamic sweep-out of excess vein dipoles when stress activates cross-slip
        sweep_mult = 1.0 + p["c_sweep"] * self.phi_psb * (y_c_tau / p["y_c0"] - 1.0)
        drho = (inv_l / p["b"] - 2.0 * y_c_tau * sweep_mult * self.rho / p["b"]) * abs_dg
        self.rho = np.clip(self.rho + drho, 1.0e11, 5.0e15)

        # 3. Substructure length scale d_struct (fast refinement, slow recovery)
        tau_safe = np.maximum(tau_abs, 15.0)
        d_eq = np.clip(p["K_sim"] * p["mu"] * p["b"] / tau_safe, p["d_struct_min"], p["d_struct_max"])
        rate_d = np.where(d_eq < self.d_struct, p["c_refine"], p["c_recover"])
        self.d_struct = np.clip(self.d_struct + rate_d * (d_eq - self.d_struct) * abs_dg,
                                p["d_struct_min"], p["d_struct_max"])

        # 4. PSB localization state phi_psb
        above_nuc = tau_abs > p["tau_psb_nuc"]
        dphi = np.where(
            above_nuc,
            p["c_psb_grow"] * (1.0 - self.phi_psb) * abs_dg,
            -p["c_psb_heal"] * self.phi_psb * abs_dg,
        )
        self.phi_psb = np.clip(self.phi_psb + dphi, 0.0, 1.0)

        # 5. Nonlinear kinematic back-stress chi (bounded by saturation)
        sub_factor = np.sqrt(p["d_struct_0"] / self.d_struct)
        chi_sat = (p["c_chi"] / p["d_chi"]) * sub_factor
        dchi = p["c_chi"] * sub_factor * dgamma - p["d_chi"] * self.chi * abs_dg
        self.chi = np.clip(self.chi + dchi, -1.2 * chi_sat, 1.2 * chi_sat)

        # 6. Path-integrated stored dislocation energy density [J/m^2]
        p_irr = p["p_irr_min"] + (p["p_irr_max"] - p["p_irr_min"]) * self.phi_psb
        normal_factor = 1.0 + p["k_normal"] * np.maximum(sigma_n, 0.0) / p["sigma_y_ref"]
        dW_vol = 1.0e6 * np.abs(tau * dgamma)
        dG = p["xi_stored"] * p_irr * normal_factor * dW_vol * self.band_len
        self.G_acc += dG
        return dG

    def run_single_cycle(self, s_max, s_min, n_substeps=16):
        s_mean = 0.5 * (s_max + s_min)
        s_amp = 0.5 * (s_max - s_min)
        dt = 1.0 / n_substeps
        dG_cycle = np.zeros((self.G, self.S), dtype=float)
        for k in range(n_substeps):
            theta = 2.0 * math.pi * (k + 0.5) / n_substeps
            s_t = s_mean + s_amp * math.sin(theta)
            dG_cycle += self.step_substep(s_t, dt)

        self.cycle_count += 1.0
        self._check_initiation(self.cycle_count)
        return dG_cycle

    def _check_initiation(self, current_N):
        max_G = np.max(self.G_acc, axis=1)
        newly_init = np.isnan(self.init_cycle) & (max_G >= self.p["G_c"])
        self.init_cycle[newly_init] = current_N

    def run_constant_block(self, s_max, s_min, n_cycles, stop_frac=0.92, n_substeps=16):
        remaining = float(n_cycles)
        exact_warmup = min(8, int(remaining))
        for _ in range(exact_warmup):
            self.run_single_cycle(s_max, s_min, n_substeps=n_substeps)
            remaining -= 1.0
            if stop_frac is not None and np.mean(~np.isnan(self.init_cycle)) >= stop_frac:
                return

        while remaining > 0.5:
            if stop_frac is not None and np.mean(~np.isnan(self.init_cycle)) >= stop_frac:
                return

            rho_0 = self.rho.copy()
            d_0 = self.d_struct.copy()
            phi_0 = self.phi_psb.copy()

            dG = self.run_single_cycle(s_max, s_min, n_substeps=n_substeps)
            remaining -= 1.0
            if remaining <= 0.5:
                break

            drho = self.rho - rho_0
            dd = self.d_struct - d_0
            dphi = self.phi_psb - phi_0

            uninit = np.isnan(self.init_cycle)
            if not np.any(uninit):
                return

            rel_rho = np.percentile(np.abs(drho[uninit]) / (np.abs(self.rho[uninit]) + 1e11), 95)
            rel_d = np.percentile(np.abs(dd[uninit]) / (np.abs(self.d_struct[uninit]) + 1e-8), 95)
            rel_phi = np.percentile(np.abs(dphi[uninit]), 95)

            max_rate = max(rel_rho / 0.06, rel_d / 0.06, rel_phi / 0.05, 1e-9)
            jump_state = max(1, int(1.0 / max_rate))

            max_G_u = np.max(self.G_acc[uninit], axis=1)
            dG_u = np.max(dG[uninit], axis=1)
            active = dG_u > 1e-10
            if np.any(active):
                rem_c = (self.p["G_c"] - max_G_u[active]) / dG_u[active]
                pos_c = rem_c[rem_c > 0]
                jump_init = max(1, int(0.30 * np.percentile(pos_c, 20))) if len(pos_c) > 0 else 1
            else:
                jump_init = int(remaining)

            jump = min(int(remaining), jump_state, jump_init, 50000)
            if jump <= 1:
                continue

            self.rho = np.clip(self.rho + drho * jump, 1.0e11, 5.0e15)
            self.d_struct = np.clip(self.d_struct + dd * jump, self.p["d_struct_min"], self.p["d_struct_max"])
            self.phi_psb = np.clip(self.phi_psb + dphi * jump, 0.0, 1.0)

            G_before = self.G_acc.copy()
            self.G_acc = self.G_acc + dG * jump
            max_G_before = np.max(G_before, axis=1)
            max_G_after = np.max(self.G_acc, axis=1)
            crossed = np.isnan(self.init_cycle) & (max_G_after >= self.p["G_c"])
            if np.any(crossed):
                frac = (self.p["G_c"] - max_G_before[crossed]) / np.maximum(
                    max_G_after[crossed] - max_G_before[crossed], 1e-12
                )
                self.init_cycle[crossed] = self.cycle_count + np.clip(frac, 0.0, 1.0) * jump

            self.cycle_count += jump
            remaining -= jump


def grain_quantiles(ni, max_cycles=3_000_000):
    filled = np.where(np.isnan(ni), float(max_cycles), ni)
    p10, p50, p90 = np.percentile(filled, [10, 50, 90])
    frac = float(np.mean(~np.isnan(ni)))
    return float(p10), float(p50), float(p90), frac


# ---------------------------------------------------------------------------
# 3. Sensitivity Sweep over beta_cs & Two-Step (n1/N1, n2/N2) Map
# ---------------------------------------------------------------------------

def run_v2_benchmark_and_sensitivity():
    t0 = time.time()
    poly = build_polycrystal(n_grains=120, seed=2026, mean_d_um=45.0, sigma_ln_d=0.35)

    # --- Part 1: Sensitivity sweep over cross-slip annihilation strength beta_cs ---
    # Compare two finite-life stress levels: H = 290 MPa vs L = 250 MPa (both with finite N50
    # so n1/N1 and n2/N2 are exact, uncensored two-step fractions!)
    print("=== 1. Sensitivity Sweep over Cross-Slip Annihilation Strength beta_cs ===")
    print("    (Two-step H=290 MPa <-> L=250 MPa at n1/N1 = 0.40, zero refitting)")
    beta_values = [0.0, 0.2, 0.6, 1.5]
    sens_records = []

    for beta_cs in beta_values:
        p = default_316l_params()
        p["beta_cs"] = beta_cs
        model = CrystalPlasticity316L(poly, p)

        # CA baselines at 290 MPa and 250 MPa
        model.reset()
        model.run_constant_block(290.0, -290.0, n_cycles=3_000_000, stop_frac=0.92)
        ni_H = model.init_cycle.copy()
        _, N50_H, _, _ = grain_quantiles(ni_H)

        model.reset()
        model.run_constant_block(250.0, -250.0, n_cycles=3_000_000, stop_frac=0.92)
        ni_L = model.init_cycle.copy()
        _, N50_L, _, _ = grain_quantiles(ni_L)

        ca_H_c = np.where(np.isnan(ni_H), 3_000_000.0, ni_H)
        ca_L_c = np.where(np.isnan(ni_L), 3_000_000.0, ni_L)

        # Hi-Lo: 40% of N50_H at 290, then 250
        n1_hl = max(10, int(0.40 * N50_H))
        model.reset()
        model.run_constant_block(290.0, -290.0, n_cycles=n1_hl, stop_frac=None)
        model.run_constant_block(250.0, -250.0, n_cycles=3_000_000, stop_frac=0.92)
        ni_hl = model.init_cycle.copy()
        seq_hl = (~np.isnan(ni_hl)) & (ni_hl > n1_hl)
        D_hl = n1_hl / ca_H_c[seq_hl] + (ni_hl[seq_hl] - n1_hl) / ca_L_c[seq_hl]
        D_hl_med = float(np.median(D_hl))

        # Lo-Hi: 40% of N50_L at 250, then 290
        n1_lh = max(10, int(0.40 * N50_L))
        model.reset()
        model.run_constant_block(250.0, -250.0, n_cycles=n1_lh, stop_frac=None)
        model.run_constant_block(290.0, -290.0, n_cycles=3_000_000, stop_frac=0.92)
        ni_lh = model.init_cycle.copy()
        seq_lh = (~np.isnan(ni_lh)) & (ni_lh > n1_lh)
        D_lh = n1_lh / ca_L_c[seq_lh] + (ni_lh[seq_lh] - n1_lh) / ca_H_c[seq_lh]
        D_lh_med = float(np.median(D_lh))

        rec = {
            "beta_cs": beta_cs,
            "N50_290": N50_H,
            "N50_250": N50_L,
            "D_HiLo_med": D_hl_med,
            "D_LoHi_med": D_lh_med,
        }
        sens_records.append(rec)
        print(f"  beta_cs={beta_cs:3.1f} | N50(290)={N50_H:7.0f}, N50(250)={N50_L:8.0f} | "
              f"Hi-Lo D={D_hl_med:.3f} | Lo-Hi D={D_lh_med:.3f}")

    # --- Part 2: Detailed Two-Step Damage-Interaction Curve (n1/N1 vs n2/N2) at beta_cs = 0.20 ---
    print("\n=== 2. Two-Step Damage-Interaction Curve (beta_cs = 0.20, H=290 MPa <-> L=250 MPa) ===")
    p_ref = default_316l_params()
    model = CrystalPlasticity316L(poly, p_ref)

    # Full CA curve
    ca_amps = [320.0, 290.0, 250.0, 225.0, 205.0]
    ca_res = {}
    for amp in ca_amps:
        model.reset()
        model.run_constant_block(amp, -amp, n_cycles=3_000_000, stop_frac=0.92)
        p10, p50, p90, frac = grain_quantiles(model.init_cycle)
        ca_res[amp] = {"ni": model.init_cycle.copy(), "p10": p10, "p50": p50, "p90": p90, "frac": frac}
        print(f"  CA {amp:5.1f} MPa | init={frac*100:5.1f}% | N10={p10:8.0f} | N50={p50:8.0f} | N90={p90:8.0f}")

    N50_H = ca_res[290.0]["p50"]
    N50_L = ca_res[250.0]["p50"]
    ca_H_c = np.where(np.isnan(ca_res[290.0]["ni"]), 3_000_000.0, ca_res[290.0]["ni"])
    ca_L_c = np.where(np.isnan(ca_res[250.0]["ni"]), 3_000_000.0, ca_res[250.0]["ni"])

    splits = [0.20, 0.40, 0.60, 0.80]
    hilo_curve, lohi_curve = [], []
    print("\n  Two-step cycle-ratio splits (population median n1/N50_1 vs remaining n2/N50_2):")
    for f1 in splits:
        # Hi-Lo
        n1_hl = max(10, int(f1 * N50_H))
        model.reset()
        model.run_constant_block(290.0, -290.0, n_cycles=n1_hl, stop_frac=None)
        model.run_constant_block(250.0, -250.0, n_cycles=3_000_000, stop_frac=0.92)
        ni_hl = model.init_cycle.copy()
        _, N50_hl, _, _ = grain_quantiles(ni_hl)
        n2_hl_med = max(N50_hl - n1_hl, 0.0)
        f2_hl = n2_hl_med / N50_L
        seq_hl = (~np.isnan(ni_hl)) & (ni_hl > n1_hl)
        D_hl_g = n1_hl / ca_H_c[seq_hl] + (ni_hl[seq_hl] - n1_hl) / ca_L_c[seq_hl]
        hilo_curve.append((f1, f2_hl, float(np.median(D_hl_g)), float(np.percentile(D_hl_g, 25)), float(np.percentile(D_hl_g, 75))))

        # Lo-Hi
        n1_lh = max(10, int(f1 * N50_L))
        model.reset()
        model.run_constant_block(250.0, -250.0, n_cycles=n1_lh, stop_frac=None)
        model.run_constant_block(290.0, -290.0, n_cycles=3_000_000, stop_frac=0.92)
        ni_lh = model.init_cycle.copy()
        _, N50_lh, _, _ = grain_quantiles(ni_lh)
        n2_lh_med = max(N50_lh - n1_lh, 0.0)
        f2_lh = n2_lh_med / N50_H
        seq_lh = (~np.isnan(ni_lh)) & (ni_lh > n1_lh)
        D_lh_g = n1_lh / ca_L_c[seq_lh] + (ni_lh[seq_lh] - n1_lh) / ca_H_c[seq_lh]
        lohi_curve.append((f1, f2_lh, float(np.median(D_lh_g)), float(np.percentile(D_lh_g, 25)), float(np.percentile(D_lh_g, 75))))

        print(f"    n1/N1={f1:.2f} | Hi-Lo: n2/N2={f2_hl:.3f} (D_pop={f1+f2_hl:.3f}, D_grain_med={np.median(D_hl_g):.3f}) | "
              f"Lo-Hi: n2/N2={f2_lh:.3f} (D_pop={f1+f2_lh:.3f}, D_grain_med={np.median(D_lh_g):.3f})")

    # --- Part 3: Overload, Underload, and Periodic OL check with v2 frozen params ---
    print("\n=== 3. Overload / Underload / Periodic OL Verification (beta_cs = 0.20) ===")
    max_m = np.max(np.abs(poly["P11"]), axis=1)
    soft_mask = max_m >= np.percentile(max_m, 85)
    ca_225_c = np.where(np.isnan(ca_res[225.0]["ni"]), 3_000_000.0, ca_res[225.0]["ni"])
    ca_320_c = np.where(np.isnan(ca_res[320.0]["ni"]), 3_000_000.0, ca_res[320.0]["ni"])

    # Single tensile OL (+420 -> 250 MPa)
    model.reset()
    model.run_constant_block(250.0, -250.0, n_cycles=50, stop_frac=None)
    model.run_single_cycle(420.0, 0.0, n_substeps=24)
    sres_ol = float(np.mean(-model.p["H_bz"] * (model.eps_p[soft_mask, 0, 0] - np.mean(model.eps_p[:, 0, 0]))))
    model.run_constant_block(250.0, -250.0, n_cycles=3_000_000, stop_frac=0.92)
    ni_ol = model.init_cycle.copy()
    v_ol = ~np.isnan(ni_ol)
    D_ol = ni_ol[v_ol] / ca_L_c[v_ol]
    print(f"  Single Tensile OL (+420 -> 250 MPa): Median N_i/N_CA = {np.median(D_ol):.3f} | soft sigma_res = {sres_ol:+.1f} MPa")

    # OL + Underload (+420/-420 -> 250 MPa)
    model.reset()
    model.run_constant_block(250.0, -250.0, n_cycles=50, stop_frac=None)
    model.run_single_cycle(420.0, -420.0, n_substeps=24)
    sres_olul = float(np.mean(-model.p["H_bz"] * (model.eps_p[soft_mask, 0, 0] - np.mean(model.eps_p[:, 0, 0]))))
    model.run_constant_block(250.0, -250.0, n_cycles=3_000_000, stop_frac=0.92)
    ni_olul = model.init_cycle.copy()
    v_olul = ~np.isnan(ni_olul)
    D_olul = ni_olul[v_olul] / ca_L_c[v_olul]
    print(f"  OL + Underload (+420/-420 -> 250):   Median N_i/N_CA = {np.median(D_olul):.3f} | soft sigma_res = {sres_olul:+.1f} MPa")

    # Periodic OL (1x320 every 2500x225 MPa)
    model.reset()
    for _ in range(300):
        if np.mean(~np.isnan(model.init_cycle)) >= 0.92:
            break
        model.run_single_cycle(320.0, -320.0)
        model.run_constant_block(225.0, -225.0, n_cycles=2500, stop_frac=0.92)
    ni_pol = model.init_cycle.copy()
    v_pol = ~np.isnan(ni_pol)
    n_ol_g = np.floor(ni_pol[v_pol] / 2501.0) + 1.0
    D_pol = n_ol_g / ca_320_c[v_pol] + (ni_pol[v_pol] - n_ol_g) / ca_225_c[v_pol]
    print(f"  Periodic OL (1x320 / 2500x225 MPa):  Median Miner Sum D = {np.median(D_pol):.3f}")

    elapsed = time.time() - t0
    print(f"\nCompleted v2 sensitivity & two-step validation in {elapsed:.1f} s.")

    # --- Plot 3-Panel Validation & Sensitivity Figure ---
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=160)
    plt.rcParams["font.sans-serif"] = "DejaVu Sans"

    # Panel A: Cross-Slip Annihilation Sensitivity (beta_cs vs D_Miner)
    ax = axes[0]
    bs = [r["beta_cs"] for r in sens_records]
    d_hl_s = [r["D_HiLo_med"] for r in sens_records]
    d_lh_s = [r["D_LoHi_med"] for r in sens_records]
    ax.axhspan(0.43, 0.77, color="#dc2626", alpha=0.10, label="316L lit. Hi–Lo band (0.43–0.77)")
    ax.axhspan(1.10, 2.00, color="#16a34a", alpha=0.10, label="316L lit. Lo–Hi band (1.1–2.0)")
    ax.axhline(1.0, color="#334155", ls="--", lw=1.3)
    ax.plot(bs, d_hl_s, "o-", color="#dc2626", lw=2.2, ms=6.5, label="Model Hi–Lo (290→250)")
    ax.plot(bs, d_lh_s, "s-", color="#16a34a", lw=2.2, ms=6.5, label="Model Lo–Hi (250→290)")
    ax.set_yscale("log")
    ax.set_xlabel("Cross-Slip Annihilation Strength $\\beta_{cs}$")
    ax.set_ylabel("Median Miner Sum $D$ at Initiation (log scale)")
    ax.set_title("A. Effect of $y_c(\\tau)$ Cross-Slip Strength")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(frameon=False, fontsize=7.8, loc="upper right")

    # Panel B: Two-Step Damage-Interaction Map (n1/N1 vs n2/N2)
    ax = axes[1]
    x_line = np.linspace(0, 1, 100)
    ax.plot(x_line, 1.0 - x_line, "--", color="#334155", lw=1.5, label="Palmgren–Miner ($D = 1.0$)")
    # Literature reference envelopes for 316L (Hi-Lo D=0.43-0.77, Lo-Hi D=1.1-2.0)
    ax.fill_between(x_line, np.maximum(0.43 - x_line, 0), np.maximum(0.77 - x_line, 0),
                    color="#dc2626", alpha=0.10, label="316L Hi–Lo exp. band")
    ax.fill_between(x_line, np.maximum(1.10 - x_line, 0), np.maximum(2.00 - x_line, 0),
                    color="#16a34a", alpha=0.10, label="316L Lo–Hi exp. band")

    hl_x = [0.0] + [r[0] for r in hilo_curve] + [1.0]
    hl_y = [1.0] + [r[1] for r in hilo_curve] + [0.0]
    lh_x = [0.0] + [r[0] for r in lohi_curve] + [1.0]
    lh_y = [1.0] + [r[1] for r in lohi_curve] + [0.0]

    ax.plot(hl_x, hl_y, "o-", color="#dc2626", lw=2.2, ms=6, label="Model Hi–Lo (290→250)")
    ax.plot(lh_x, lh_y, "s-", color="#16a34a", lw=2.2, ms=6, label="Model Lo–Hi (250→290)")
    ax.set_xlabel("Block 1 Cycle Ratio $n_1 / N_{i,1}$")
    ax.set_ylabel("Remaining Block 2 Ratio $n_2 / N_{i,2}$")
    ax.set_title("B. Two-Step Damage Interaction ($\\beta_{cs}=0.20$)")
    ax.set_xlim(0, 1.05)
    ax.set_ylim(0, max(max(lh_y) * 1.15, 1.8))
    ax.grid(True, ls=":", alpha=0.5)
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")

    # Panel C: Summary Bar Chart of All Blind VA Sequence Effects (v2)
    ax = axes[2]
    labels = ["Hi–Lo\n(290→250)", "Lo–Hi\n(250→290)", "Single OL\n(+420)", "OL + UL\n(+420/-420)", "Periodic OL\n(320/225)"]
    meds = [hilo_curve[1][2], lohi_curve[1][2], float(np.median(D_ol)), float(np.median(D_olul)), float(np.median(D_pol))]
    q25s = [hilo_curve[1][3], lohi_curve[1][3], float(np.percentile(D_ol, 25)), float(np.percentile(D_olul, 25)), float(np.percentile(D_pol, 25))]
    q75s = [hilo_curve[1][4], lohi_curve[1][4], float(np.percentile(D_ol, 75)), float(np.percentile(D_olul, 75)), float(np.percentile(D_pol, 75))]
    cols = ["#dc2626" if m < 0.98 else "#16a34a" for m in meds]

    xp = np.arange(len(labels))
    ax.axhline(1.0, color="#334155", ls="--", lw=1.5, label="Palmgren–Miner ($D = 1.0$)")
    ax.set_yscale("log")
    ax.bar(xp, meds, color=cols, alpha=0.82, width=0.55)
    yerr = [np.maximum(np.array(meds) - np.array(q25s), 0.0), np.maximum(np.array(q75s) - np.array(meds), 0.0)]
    ax.errorbar(xp, meds, yerr=yerr, fmt="none", ecolor="#334155", capsize=4, lw=1.3)
    for i, m in enumerate(meds):
        ax.text(i, max(q75s[i], m) * 1.15, f"{m:.2f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(xp)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Effective Miner Sum $D$ at Initiation (log scale)")
    ax.set_title("C. Blind VA Sequence Summary (v2, $y_c(\\tau)$)")
    ax.set_ylim(0.18, max(max(q75s), max(meds)) * 2.2)
    ax.grid(True, axis="y", which="both", ls=":", alpha=0.5)
    ax.legend(frameon=False, fontsize=8.2, loc="upper right")

    plt.tight_layout()
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    fig_dir = os.path.join(base_dir, "figures")
    res_dir = os.path.join(base_dir, "results")
    os.makedirs(fig_dir, exist_ok=True)
    os.makedirs(res_dir, exist_ok=True)
    out_png = os.path.join(fig_dir, "pc506_316l_v2_sensitivity.png")
    plt.savefig(out_png, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved v2 sensitivity figure to {out_png}")
    out_json = os.path.join(res_dir, "pc506_316l_v2_results.json")
    payload = {
        "problem_id": "PC-506",
        "alloy": "AISI 316L (EN 1.4404), solution-annealed",
        "seed": 2026,
        "n_grains": poly["n_grains"],
        "E_vrh_GPa": round(poly["E_vrh"] / 1e3, 2),
        "G_vrh_GPa": round(poly["G_vrh"] / 1e3, 2),
        "nu_vrh": round(poly["nu_vrh"], 3),
        "beta_cs_sensitivity": sens_records,
        "ca_baseline_beta020": {str(k): {kk: vv for kk, vv in v.items() if kk != "ni"} for k, v in ca_res.items()},
        "twostep_hilo_beta020": [
            {"n1_over_N1": r[0], "n2_over_N2": r[1], "D_pop": round(r[0] + r[1], 4), "D_grain_med": r[2], "D_grain_q25": r[3], "D_grain_q75": r[4]}
            for r in hilo_curve
        ],
        "twostep_lohi_beta020": [
            {"n1_over_N1": r[0], "n2_over_N2": r[1], "D_pop": round(r[0] + r[1], 4), "D_grain_med": r[2], "D_grain_q25": r[3], "D_grain_q75": r[4]}
            for r in lohi_curve
        ],
        "single_ol_250": {"D_med": float(np.median(D_ol)), "soft_sigma_res_MPa": sres_ol},
        "ol_ul_250": {"D_med": float(np.median(D_olul)), "soft_sigma_res_MPa": sres_olul},
        "periodic_ol_320_225": {"D_med": float(np.median(D_pol))},
    }
    with open(out_json, "w") as jf:
        json.dump(payload, jf, indent=2)
    print(f"Saved v2 numerical results to {out_json}")


if __name__ == "__main__":
    run_v2_benchmark_and_sensitivity()
