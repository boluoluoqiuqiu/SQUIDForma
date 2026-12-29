"""Symmetric dc SQUID white noise and working-point calculation."""
from dataclasses import asdict, dataclass, field
from math import cos, exp, expm1, inf, isfinite, log1p, pi, sin, sqrt, tanh

import numpy as np
from numba import njit

from . import fll
from .parameters import (
    HANDBOOK_DOMAIN,
    DAMPED_BC_MAX,
    DRUNG_DOMAIN,
    LANGEVIN_DOMAIN,
    MAX_DAMPING_RATIO,
    H,
    KB,
    PHI0,
    Config,
    effective_beta,
    focusing_factor,
    resolve,
)


@dataclass(frozen=True)
class Solver:
    method: str = "fit"
    quality: str = "standard"
    seed: int = 5489
    fixed_bias: float | None = None
    flux: float = 0.25

    def __post_init__(self):
        if self.method not in {"fit", "langevin"} or self.quality not in PRESETS:
            raise ValueError("未识别的计算模型或档位。")
        if self.fixed_bias is not None and not 0 < self.fixed_bias <= 10:
            raise ValueError("归一化偏置 i_b 须在 (0, 10]。")
        if not 0 < self.flux < 0.5:
            raise ValueError("归一化工作磁通须在 (0, 0.5)。")
        if self.method == "fit" and (self.fixed_bias is not None or self.flux != 0.25):
            raise ValueError("经验公式使用文献工作点。请清空指定偏置并保留默认工作磁通。")


@dataclass
class Result:
    design: dict
    values: dict
    config: Config
    solver: Solver
    warnings: list
    diagnostics: dict = field(default_factory=dict)
    series: dict = field(default_factory=dict)

    def parameter_label(self, key, spec):
        if key == "Vpp" and self.solver.method == "fit":
            return "峰峰电压摆幅（居中估算）"
        return spec.label


# Normalized times. Each setting uses independent contiguous white-noise blocks.
# The longest setting is intended for a final working-point review.
PRESETS = {
    "preview": (288, 768, 32, 96.0, 0.07, 11),
    "standard": (1280, 3840, 72, 144.0, 0.045, 17),
    "verify": (3900, 12000, 144, 192.0, 0.03, 25),
}


def noise_bracket(gamma_beta):
    return 80 * gamma_beta + expm1(4.1 * log1p(4 * gamma_beta))


def fit_normalized(beta, gamma):
    """Eqs. (2.47)–(2.50); independent voltage fit from Fig. 2.16(b)."""
    product = beta * gamma
    transfer = (7.3 * beta**0.15 / (1 + beta)) / ((80 * product) ** 0.4 + 0.35 * (4 * product) ** 2.5)
    flux_psd = (1 + beta) / 40 * 0.8 * noise_bracket(product)
    voltage_independent = 0.62 * beta ** (-0.3) * (80 * product) ** 0.2
    return transfer, flux_psd, voltage_independent


@njit(cache=True, nogil=True)
def trace(beta, bc, gamma, ratio, bias, flux, dt, burn, count, block_steps, seed):
    """BAOAB Langevin integrator, or stochastic Heun for bc=0.

    x=(δ1+δ2)/2, y=(δ2−δ1)/2; dτ=2πI0R dt_phys/Φ0.
    Enpuku JAP 57 (1)-(4), K=0; JAP 58 (1)-(6), with junction labels exchanged.
    Additive one-sided drive PSDs 2Γ and 2Γ(1+2R/Rd).
    Mean voltages use x displacement, avoiding point-sampling alias.
    """
    np.random.seed(seed)
    x = 0.0
    center = pi * flux
    y = center
    vx = vy = 0.0
    a = 1.0 + 2.0 * ratio
    k = 2.0 / (pi * beta)
    finite_cap = bc > 0.0
    if finite_cap:
        cx, cy = exp(-dt / bc), exp(-a * dt / bc)
        sx = sqrt(gamma / (2 * bc) * (1 - cx * cx))
        sy = sqrt(gamma / (2 * bc) * (1 - cy * cy))
        # BAOAB has a free drift and diffusion bias z/2 coth(z/2)
        # for z = friction * dt / mass. Rescale BOTH deterministic
        # substeps separately in each mode (Sivak et al., Eq. 15).
        zx, zy = dt / bc, a * dt / bc
        hx = dt / 2 * sqrt(2 * tanh(zx / 2) / zx)
        hy = dt / 2 * sqrt(2 * tanh(zy / 2) / zy)
        kick_x, kick_y = hx / bc, hy / bc
    else:
        sx, sy = sqrt(gamma * dt), sqrt(gamma * dt / a)
        cx = cy = hx = hy = kick_x = kick_y = 0.0
    half_dt = dt / 2
    output = np.empty(count)
    at_start = 0.0
    move = 0.0
    slot = 0
    for step in range(burn + count * block_steps):
        if step == burn:
            at_start = x
        if finite_cap:
            vx += kick_x * (bias / 2 - sin(x) * cos(y))
            vy += kick_y * (-cos(x) * sin(y) - k * (y - center))
            x += hx * vx
            y += hy * vy
            vx = cx * vx + sx * np.random.standard_normal()
            vy = cy * vy + sy * np.random.standard_normal()
            x += hx * vx
            y += hy * vy
            vx += kick_x * (bias / 2 - sin(x) * cos(y))
            vy += kick_y * (-cos(x) * sin(y) - k * (y - center))
        else:
            nx, ny = sx * np.random.standard_normal(), sy * np.random.standard_normal()
            dx = bias / 2 - sin(x) * cos(y)
            dy = (-cos(x) * sin(y) - k * (y - center)) / a
            px, py = x + dt * dx + nx, y + dt * dy + ny
            x += half_dt * (dx + bias / 2 - sin(px) * cos(py)) + nx
            y += half_dt * (dy + (-cos(px) * sin(py) - k * (py - center)) / a) + ny
        if step >= burn:
            move += 1
            if move == block_steps:
                output[slot] = (x - at_start) / (dt * block_steps)
                at_start = x
                slot += 1
                move = 0
    return output


def dynamic(d, solver, include_series=True, cancel=None):
    beta, bc, gamma = (d[k] for k in ("bl", "bc", "gamma"))
    ratio = d["R"] / d["Rd"]
    bc_max = LANGEVIN_DOMAIN["bc"][1] if d["Rd"] == inf else DAMPED_BC_MAX
    if not (
        LANGEVIN_DOMAIN["bl"][0] <= beta <= LANGEVIN_DOMAIN["bl"][1]
        and 0 <= bc <= bc_max
        and 0 < gamma < 1
        and ratio <= MAX_DAMPING_RATIO
    ):
        raise ValueError(f"Langevin 工作区限制：0.012≤βL≤25，0≤βc≤{bc_max:g}，Γ<1，R/R_damping≤30。")
    scan, average, nblocks, block, cap, nflux = PRESETS[solver.quality]
    k = 2 / (pi * beta)
    a = 1 + 2 * ratio
    dt = min(cap, 0.22 * sqrt(bc / (1 + k))) if bc else min(cap, 0.30 * a / (1 + k))
    burn = int(max(100, 10 * a / k) / dt)
    if (average + nblocks * block) / dt + burn > 3_000_000:
        raise ValueError("当前刚性参数和数值档位所需的时间步过多。请降低档位或使用可解析的工艺范围。")
    normal_seed = int(solver.seed) % (2**32 - 4000)

    def sample(bias, flux, duration, seed_offset=0, blocks=1):
        if cancel and cancel():
            raise InterruptedError("计算已取消。")
        return trace(
            beta,
            bc,
            gamma,
            ratio,
            bias,
            flux,
            dt,
            burn,
            blocks,
            max(1, round(duration / dt)),
            normal_seed + seed_offset,
        )

    phi = solver.flux
    dphi = min(0.022, phi / 3, (0.5 - phi) / 3)

    def slope(bias, duration, seed=0):
        pair = (sample(bias, phi + dphi, duration, seed)[0], sample(bias, phi - dphi, duration, seed)[0])
        return (pair[0] - pair[1]) / (2 * dphi)

    bias_scan = []
    if solver.fixed_bias is None:
        # Dense scan through the first voltage branch, extended through the
        # bias region of Handbook Fig. 2.15 for possible LC-resonant slopes.
        grid = np.linspace(0.80, 2.88, 14)
        slopes = [slope(b, scan) for b in grid]
        best = np.argsort(np.abs(slopes))[-2:]
        candidates = sorted(
            set(float(b) for b in np.r_[grid[best] - 0.06, grid[best], grid[best] + 0.06])
        )
        refined = [slope(b, average * 0.60, 100) for b in candidates]
        bias = candidates[int(np.argmax(np.abs(refined)))]
        if include_series:
            bias_scan = [(float(b), float(s), "scan") for b, s in zip(grid, slopes)]
            bias_scan += [(b, float(s), "refine") for b, s in zip(candidates, refined)]
    else:
        bias = solver.fixed_bias

    di = min(0.045, bias / 2)
    blocks = sample(bias, phi, block, 200, nblocks)
    noise_mean = float(np.mean(blocks))
    psd = float(2 * round(block / dt) * dt * np.var(blocks, ddof=1))
    half_psd = float(2 * round(block / dt) * dt * np.var(blocks.reshape(-1, 2).mean(axis=1), ddof=1) * 2)
    # Evaluate the final derivative directly on the exported response curve.
    rdyn = (sample(bias + di, phi, average, 200)[0] - sample(bias - di, phi, average, 200)[0]) / (2 * di)
    # Use the same averaging interval for the modulation and its working point.
    # Under exchange symmetry V(f)=V(-f), the half period contains both extrema.
    grid = np.unique(np.r_[np.linspace(0, 0.5, nflux), phi, phi - dphi, phi + dphi])
    voltages = np.array([sample(bias, f, average, 200)[0] for f in grid])
    curve = dict(zip(grid, voltages))
    v = float(curve[phi])
    transfer_signed = float((curve[phi + dphi] - curve[phi - dphi]) / (2 * dphi))
    vmax, vmin = float(max(voltages)), float(min(voltages))
    swing = 2 * min(v - vmin, vmax - v)
    diag = dict(
        normalized_dt=dt,
        noise_block_tau=round(block / dt) * dt,
        noise_blocks=nblocks,
        normalized_psd=psd,
        normalized_psd_double_block=half_psd,
        normalized_flux_step=dphi,
        normalized_current_step=di,
        normalized_scan_tau=scan,
        normalized_response_tau=round(average / dt) * dt,
        normalized_noise_block_mean=noise_mean,
        normalized_vmin=vmin,
        normalized_vmax=vmax,
        normalized_bias=bias,
        normalized_flux=phi,
        signed_normalized_transfer=transfer_signed,
        normalized_dynamic_resistance=rdyn,
        normalized_mean_voltage=v,
        circulating_damping_multiplier=a,
        circulating_drive_psd=2 * gamma * a,
    )
    relative_error = 1 / sqrt(2 * (nblocks - 1))
    if not include_series:
        series = {}
    else:
        series = {
            "V-Phi": (("Φa/Φ₀", "V (µV)"), list(zip(grid, voltages * d["I0"] * d["R"]))),
            "偏置扫描": (("I/I₀", "d(v)/d(Φa/Φ₀)", "阶段"), bias_scan),
            "噪声块": (("块序号", "v=V/(I₀R)"), list(enumerate(blocks, 1))),
        }
    return (abs(transfer_signed), rdyn, psd, swing, vmax - vmin, bias, v, relative_error, diag, series)


def evaluate(inputs, config=Config(), solver=Solver(), *, include_series=True, cancel=None):
    d, geometry_values = resolve(inputs, config)
    return performance(d, geometry_values, config, solver, include_series=include_series, cancel=cancel)


def performance(d, geo, config, solver, *, include_series=True, cancel=None):
    """Evaluate the electrical model with an already checked geometry."""
    gamma, beta, bc = d["gamma"], d["bl"], d["bc"]
    i0, r, ls = d["I0"] * 1e-6, d["R"], d["L"] * 1e-12
    vc = i0 * r
    g = gamma * beta
    vscale = vc * PHI0 / (2 * pi)
    warnings, series, diag = [], {}, {}
    if config.override_L:
        warnings.append("βL 和能量分辨率使用输入 L，几何估计另列。")
    if config.override_Mf:
        warnings.append("反馈周期使用输入 M_f，几何估计另列。")
    if config.area_mm2 is not None:
        warnings.append("场噪声使用输入 Aeff。")
    if config.full_plane:
        warnings.append("整片地平面使用成套的 L、Aeff、Mf 提取值。孔、缝、微带及耦合估算仅作未建模全局屏蔽的参考。")
    x, t = d["d"] / d["wp"], d["a"] / d["wp"]
    diag.update(
        geometry_model="Drung / Brandt-Clem + finite slit",
        d_over_w=x,
        a_over_w=t,
        hole_model="Brandt-Clem (20)" if config.shape == "circle" else "Drung (7)-(8)",
        area_model="Drung (9)-(10)",
        slit_area_model="omitted" if not geo["Asl"] else "finite slit fit",
    )
    diag["gamma_A"] = focusing_factor(d["d"], d["D"])
    if config.ground_slit_ph is None:
        warnings.append("有限缝修正采用理想单层、外端闭合桥宽 a/2。实际接线及覆盖不同请提取复核。")
        diag["slit_fit_clipped"] = not (2 / 19 <= x <= 10 and 1 / 27 <= t <= 0.4)
        if diag["slit_fit_clipped"]:
            warnings.append("超出直缝修正范围，修正因子按边界限幅。建议提取 L、Aeff 和 Mf。")
    if config.ground_slit_ph is not None:
        warnings.append("缝电感使用局部地平面提取值。几何估算忽略剩余缝聚焦，建议使用同版图实测面积。")
    if config.london_nm:
        warnings.append("穿透修正作用于微带自感与谐振，未改变理想磁有效面积和孔电感。")
    if config.override_Mf and d["Mf"] ** 2 > d["L"] * geo["Lfl"] * 1e3:
        warnings.append("外部 Mf 与当前 L、估计 LFL 混算将得到 k>1。请核对同一版图的三项提取值。")
    if not config.override_Mf:
        warnings.append("Mf 按紧耦合上覆绕组估算，少匝、覆盖不足、回线和跨接均可能引入偏差。")
    if abs(bc - 0.5) > 0.15 and solver.method == "fit":
        diag["beta_c_note"] = "βc 仅参与经验模型适用域判断"
    if d["a"] > 0.2 * d["d"]:
        warnings.append("缝相对孔较宽，建议用版图提取值复核磁通聚焦与电感。")
    diag.update(
        shape=config.shape,
        area_source="external" if config.area_mm2 else "geometry",
        inductance_source="external" if config.override_L else "geometry",
        mutual_source="external" if config.override_Mf else "geometry",
        slit_source="local groundplane extraction"
        if config.ground_slit_ph
        else "Drung CPS + finite slit fit",
        remaining_clearance_um=geo["margin"] - d["reserve"],
    )
    ratio = r / d["Rd"]
    direct_sv = bias = vb = se = None
    diag["R_over_Rd"] = ratio
    if solver.method == "fit" and d["Rd"] == inf:
        if not (
            HANDBOOK_DOMAIN["bl"][0] < beta <= HANDBOOK_DOMAIN["bl"][1]
            and 0 < g <= HANDBOOK_DOMAIN["gb"][1]
            and gamma < 1
            and 0 <= bc <= HANDBOOK_DOMAIN["bc"][1]
        ):
            raise ValueError("Handbook 拟合要求 0.5<βL≤5.2，0<ΓβL≤1.25，Γ<1，0≤βc≤1。")
        if not (0.6 <= beta <= 4 and 0.0125 <= g and 0.35 <= bc <= 0.65):
            warnings.append("设计偏离 Handbook Fig. 2.16 的主要范围（βL 0.6–4，ΓβL≥0.0125，基准 βc=0.5）。")
        transfer, sphi, direct_sv = fit_normalized(beta, gamma)
        bracket = noise_bracket(g)
        epsilon_53 = PHI0**2 * (1 + beta) * bracket / (r * beta * 100 * pi)
        diag.update(
            electrical_model="Handbook (2.47)–(2.53)",
            normalized_energy_ratio_eq251=bracket / (100 * g),
            normalized_energy_reference_eq252=1 + beta,
            baseline_energy_eq253_h=epsilon_53 / H,
        )
        beff = beta
        rdyn = r
        v_per_flux = transfer * vc / PHI0
        flux_psd = sphi * PHI0**3 / (2 * pi * vc)
        voltage_psd = flux_psd * v_per_flux**2
        usable = vpp = transfer / pi
    elif solver.method == "fit":
        if not (0 < g < DRUNG_DOMAIN["gb"][1] and 0 <= bc <= DRUNG_DOMAIN["bc"][1]):
            raise ValueError("有限阻尼经验估算要求 0<ΓβL<0.8 且 0≤βc≤1。大电容请用 Langevin 仿真。")
        # Drung (13)-(17). Use the parallel impedance at Vb ≈ I0 R / π.
        alpha = 1 - sqrt(g)
        beff = effective_beta(beta, ratio, 1 / pi)
        transfer = 4 * alpha / (1 + beff)
        v_per_flux = transfer * vc / PHI0
        usable = vpp = alpha * (4 - alpha) / (pi * (1 + beff))
        rdyn = r / sqrt(2)
        # Only the direct Johnson term 2 kBT L/Rd scales with the shunt.
        energy = (4 + 2 * ratio + 2 * (r / (ls * v_per_flux)) ** 2) * KB * d["T"] * ls / r
        flux_psd = 2 * ls * energy
        voltage_psd = flux_psd * v_per_flux**2
        diag.update(
            electrical_model="Drung (13)–(17)", drung_alpha=alpha,
            assumed_josephson_frequency_Hz=vc / (pi * PHI0),
        )
        if d["Rd"] != r:
            warnings.append("Drung 式 (17) 按 Rd=R 验证。其他阻值仅缩放直接热噪声并沿用混频项，接近开路时请用 Langevin 复核。")
        if beta < 0.9 or bc > 0.1:
            warnings.append("偏离 Drung 式 (14) 的主要条件（βL>0.9、βc≪1），建议用 Langevin 复核。")
    else:
        transfer, r_norm, sv_num, usable, vpp, bias, vb, se, dynamic_diag, series = dynamic(
            d, solver, include_series=include_series, cancel=cancel
        )
        diag.update(
            dynamic_diag, electrical_model="Langevin RCSJ", josephson_frequency_Hz=abs(vb * vc) / PHI0
        )
        if bc > LANGEVIN_DOMAIN["bc"][1]:
            warnings.append("高 βc 扩展区：可能存在滞回或不同电压支。按静止初态积分，请核对偏置、种子和实测 V–Φ 曲线。")
        if transfer < 1e-3 or sv_num <= 0 or vb <= 0:
            raise ValueError("工作点的平均电压、传递系数或白噪声低于当前仿真分辨能力。")
        beff = effective_beta(beta, ratio, vb)
        rdyn = r_norm * r
        v_per_flux = transfer * vc / PHI0
        voltage_psd = sv_num * vscale
        flux_psd = voltage_psd / v_per_flux**2
        if not 0.65 <= diag["normalized_psd_double_block"] / sv_num <= 1.35:
            warnings.append("加倍噪声块长后 PSD 变化超过 35%，请检查白噪声平台或以多种子复核。")
        if solver.fixed_bias is None and (bias <= 0.81 or bias >= 2.87):
            warnings.append("工作点靠近偏置扫描边界，可手动复核附近偏置。")
    if solver.method == "fit":
        if d["Rd"] == inf:
            warnings.append("经验模式按正弦最大斜率估算 2δV。ΔV 按工作点电压居中估算，实际峰峰值请用 Langevin 曲线核对。")
        else:
            warnings.append("有限阻尼按 Drung 式 (16) 估算 2δV，按居中近似 ΔV≈2δV。")
        if config.rdyn_ohm is not None:
            rdyn = config.rdyn_ohm
        elif d["Rd"] == inf:
            warnings.append("读出电流噪声使用经验动态电阻估计，开路近似取 R。")
        else:
            warnings.append("读出电流噪声使用有限阻尼动态电阻估计 R/√2。")
    voltage = sqrt(voltage_psd)
    flux = sqrt(flux_psd)
    area = geo["A"] * 1e-6
    fe = d["en"] * 1e-9 / v_per_flux
    fi = d["in"] * 1e-12 * abs(rdyn) / v_per_flux
    total = sqrt(flux**2 + fe**2 + fi**2)
    values = {
        **geo,
        "B": flux / area * 1e15,
        "F": flux / PHI0 * 1e6,
        "Vphi": transfer * vc * 1e6,
        "Rdyn": rdyn,
        "BF": PHI0 / area * 1e9,
        "Vs": usable * vc * 1e6,
        "Vpp": vpp * vc * 1e6,
        "energy": flux_psd / (2 * ls * H),
        "Bs": total / area * 1e15,
        "Fs": total / PHI0 * 1e6,
        "Es": total**2 / (2 * ls * H),
        "Vn": voltage * 1e9,
        "Vn_fit": sqrt(direct_sv * vscale) * 1e9 if direct_sv is not None else None,
        "Mdyn": abs(rdyn) / v_per_flux * 1e12,
        "If": PHI0 / (d["Mf"] * 1e-12) * 1e6,
        "gb": g,
        "beff": beff,
        "Lf": (PHI0 / (2 * pi)) ** 2 / (KB * d["T"]) * 1e9,
        "Ib": bias * d["I0"] if bias is not None else None,
        "Vb": vb * vc * 1e6 if vb is not None else None,
        "fV": fe / PHI0 * 1e6,
        "fI": fi / PHI0 * 1e6,
        "noise_se": se * voltage * 1e9 if se is not None else None,
    }
    return attach_range(d, values, config, solver, warnings, diag, series)


def attach_range(d, values, config, solver, warnings, diag, series):
    """Apply the FLL calibration to a computed operating point."""
    values.update(fll.limits(d, values))
    warnings.extend(fll.conditions(values))
    diag.update(fll_adc_multiplier=fll.ADC_FACTOR, fll_status=fll.range_status(values))
    if not all(v is None or isfinite(v) for v in values.values()):
        raise ValueError("求值产生非有限性能值，请缩小输入范围。")
    return Result(d, values, config, solver, warnings, diag, series)


def recalculate_range(result, inputs):
    """Reuse the same white-noise estimate for a change of FLL scale only."""
    d = result.design | {k: inputs[k] for k in fll.FLL_DEFAULTS}
    extra = fll.conditions(result.values)
    notes = result.warnings[: -len(extra)] if extra else result.warnings.copy()
    return attach_range(
        d,
        result.values.copy(),
        result.config,
        result.solver,
        notes,
        result.diagnostics.copy(),
        result.series,
    )


def settings(result):
    from . import __version__

    return {
        "version": __version__,
        "device": "BareWasher",
        **asdict(result.config),
        **asdict(result.solver),
        **result.diagnostics,
    }
