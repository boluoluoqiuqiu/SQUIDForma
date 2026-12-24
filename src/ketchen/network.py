"""Linear, reciprocal quasi-static network. Matrix entries in pH, field vectors in mm²."""
from math import pi, sqrt, isfinite, inf, tanh
from types import SimpleNamespace
import numpy as np
from scipy.constants import epsilon_0, c
from .basis import hole, PERIMETER, focusing_factor, MU0, PHI0, KB, slot
from . import pickup
from .parameters import BASE, TOPO, INTEGER, NONNEG, SIGNED, independent_inputs


def check_matrix(K, stage):
    if (
        not np.isfinite(K).all()
        or np.min(np.diag(K)) <= 0
        or not np.allclose(K, K.T, atol=1e-10, rtol=1e-12)
    ):
        raise ValueError(stage + " 矩阵非有限、非对称或自感非正")
    s = np.sqrt(np.diag(K))
    if np.linalg.eigvalsh(K / np.outer(s, s))[0] < 1e-10:
        raise ValueError(stage + " 电感矩阵非正定或近奇异，请复核端口、互感与方向")


def eliminate(K, A, keep):
    # Currents at the remaining ports are independent. Internal loop fluxes are constant.
    if len(K) == keep:
        return K, A
    w = np.linalg.solve(K[keep:, keep:], K[keep:, :keep]).T
    return K[:keep, :keep] - w @ K[keep:, :keep], A[:keep] - w @ A[keep:]


def ring(shape, d, D):
    if D <= d:
        raise ValueError("外尺寸必须大于内尺寸")
    L = hole(d, D, SimpleNamespace(shape=shape))
    if shape == "circle":
        area = pi * d * D / 4 / (1 + (pi * pi / 8 - 1) * (1 - d / D) ** 2)
    else:
        area = PERIMETER[shape] / 4 * d * D * focusing_factor(d, D)
    return L, area * 1e-6


def washer(x, shape, mode, p, notes):
    d, D, a = [p[k + x] for k in ("d", "D", "a")]
    if a >= d * (0.4142135623730951 if shape == "octagon" else 1):
        raise ValueError("缝宽超出孔口")
    h, A = ring(shape, d, D)
    w = (D - d) / 2
    r = d / w
    if mode == "film":
        sl, da = slot.finite(shape, d, w, a)
        A += da
        if not (2 / 19 <= r <= 10 and 1 / 27 <= a / w <= 0.4):
            notes.append((x or "主") + " 孔有限缝修正限幅，请核验实物闭合路径与覆盖。")
    elif mode == "handbook":
        h = {"square": 1.25, "octagon": 1.05, "circle": 1.0}[shape] * MU0 * 1e6 * d
        sl = 0.3 * w
        if r >= 1:
            notes.append("手册宽垫圈孔电感用于窄环，建议改用薄膜模式。")
    else:
        h = (
            MU0
            * 1e6
            * (
                1.25 * d
                if r < 1
                else 2 * d / pi * (np.log(5 + r) + 0.25)
                if r < 10
                else 2 * (d + w) / pi * (np.log(1 + r) + 0.5)
            )
        )
        sl = 1.7 * a + 0.48 * w
        A = d * D * 1e-6
    return SimpleNamespace(
        d=d, width=w, shape=shape, h=h, sl=sl, A=A, L=h + sl + p["Ladd" + x if x else "LwAdd"]
    )


def coil(x, W, p, cfg, notes, offset=0):
    n, w, s, g, res = (p[k + x] for k in "Nwsgr")
    g += offset
    build = g + n * w + (n - 1) * s
    margin = W.width - build
    if margin < res - 1e-10:
        raise ValueError(f"{x} 绕组越界，单侧余量 {margin:.9g} µm，要求 {res:g} µm")
    length = PERIMETER[W.shape] * n * (W.d + g + build) * 1e-6
    screen = lambda l, t: l / tanh(t / l) if l else 0
    he = (p["h"] + screen(p["lw"], p["tw"]) + screen(p["li"], p["ti"])) * 1e-9
    lp = MU0 * he / (w * 1e-6 + 2 * he)
    cp = epsilon_0 * p["er"] * p["fringe"] * w * 1e3 / p["h"]
    # Distributed slit energy integral. A radial turn at r links the segment [0,r].
    first = (g + w / 2) / W.width
    pitch = (s + w) / W.width
    mu = first + (n - 1) * pitch / 2
    mean_min = first + pitch * (n - 1) * (2 * n - 1) / (6 * n)
    if cfg.winding == "uniform":
        mu, mean_min = 0.5, 1 / 3
    if n < 3 or (build - g) < 0.65 * W.width:
        notes.append(x + " 绕组少匝或覆盖不足，紧耦合近似需提取复核。")
    return SimpleNamespace(
        L=n * n * (W.h + W.sl * mean_min) + length * lp * 1e12,
        M=n * (W.h + W.sl * mu),
        n=n,
        m=mu,
        q=mean_min,
        first=first,
        pitch=pitch,
        build=build,
        margin=margin,
        length=length,
        cap=length * cp * 1e12,
        Z=sqrt(lp / cp),
        fs=1e-9 / ((4 if x == "i" and cfg.grounded else 2) * length * sqrt(lp * cp)),
    )


def shared(u, v, W, cfg):
    if cfg.winding == "uniform":
        q = 1 / 3
    else:
        # Exact average min over pairs of turn centers. O(min(N1,N2)).
        if u.n > v.n:
            u, v = v, u
        a = u.first + np.arange(u.n) * u.pitch
        t = np.clip(np.floor((a - v.first) / v.pitch) + 1, 0, v.n)
        q = float(np.mean((t * v.first + t * (t - 1) * v.pitch / 2 + (v.n - t) * a) / v.n))
    return u.n * v.n * (W.h + W.sl * q)


def signs(opt, key, n, default):
    a = np.asarray(opt.get(key, default), dtype=float)
    if a.shape != (n,) or not np.all(np.abs(a) == 1):
        raise ValueError(f"{key} 需 {n} 个 ±1")
    return a


def pair(opt, key, n, default):
    a = np.array(opt.get(key, default * (np.ones((n, n)) - np.eye(n))), dtype=float)
    if (
        a.shape != (n, n)
        or not np.isfinite(a).all()
        or np.any(a.diagonal() != 0)
        or not np.allclose(a, a.T, atol=1e-10, rtol=1e-12)
    ):
        raise ValueError(key + " 需对称零对角互感矩阵")
    return a * 0.5 + a.T * 0.5


def winding_block(v, mutual, count, label):
    """Unwired feedback coils in local coordinates, one row per actual winding."""
    block = np.full((count, count), mutual, dtype=float)
    np.fill_diagonal(block, v.L)
    check_matrix(block, label + " 绕组间互感")
    return block


def coupled_block(base, coupling, extra, label):
    """Test all independent currents before the series wiring removes modes."""
    joint = np.block([[base, coupling], [coupling.T, extra]])
    check_matrix(joint, label + " 联合")
    return joint


def network(p, cfg, notes):
    ports = cfg.ports
    valid = "Mf L Li Mi Lp Ap A As LFL MsFL MtFL LCL MsCL MtCL Mfc input_sign field_sign FL_sign CL_sign Mww Mii Lh Lsl Aw Cp".split()
    if set(ports) - set(valid):
        raise ValueError("未知端口 " + str(set(ports) - set(valid)))
    for k, v in ports.items():
        if k not in ("input_sign", "field_sign", "FL_sign", "CL_sign", "Mww", "Mii"):
            if (
                not isfinite(v)
                or (k.startswith("L") or k in ("A", "Ap", "Aw"))
                and v <= 0
                or k == "Cp"
                and v < 0
            ):
                raise ValueError("无效端口 " + k)
    if cfg.pickup == "external" and set(ports) & {"Lp", "Ap"}:
        raise ValueError("外接 Lp、Ap 请直接填在独立输入")
    if ports and not cfg.source.strip():
        notes.append("未登记外部值来源，请记录端口、版图与测量条件。")
    if cfg.geometry == "legacy":
        notes.append("当前选用历史方形垫圈近似，仅供对照。")
    if ports:
        notes.append("手动值不随几何更新。请核对同一版图、方向和端口层级。")
    s, b = TOPO[cfg.topology]
    n = s * b
    W = washer("", cfg.shape, cfg.geometry, p, notes)
    W.h = ports.get("Lh", W.h)
    W.sl = ports.get("Lsl", W.sl)
    W.L = W.h + W.sl + p["LwAdd"]
    W.A = ports.get("Aw", W.A)
    U = coil("i", W, p, cfg, notes)
    # Coordinates: branch currents, input, FL, CL, optional independent closed loops.
    i, f, j = b, b + 1, b + 2
    size = b + 3 + (n if cfg.fl == "suspended" else 0)
    K = np.zeros((size, size))
    a = np.zeros(size)
    P = np.repeat(np.eye(b), s, axis=0)
    S = signs(ports, "input_sign", n, np.ones(n))
    F = signs(ports, "field_sign", n, ([1, -1, -1, 1][:n] if cfg.field == "balanced" else np.ones(n)))
    WW = W.L * np.eye(n) + pair(ports, "Mww", n, p.get("Mww", 0))
    II = U.L * np.eye(n) + pair(ports, "Mii", n, p.get("Mii", 0))
    primary = np.block([[WW, np.eye(n) * U.M], [np.eye(n) * U.M, II]])
    check_matrix(primary, "主孔与输入")
    K[:b, :b] = P.T @ WW @ P
    K[i, i] = S @ II @ S + 1000 * p["LiAdd"]
    K[:b, i] = K[i, :b] = P.T @ S * U.M
    if cfg.field != "shielded":
        a[:b] = P.T @ F * W.A
    a[i] = p["AtExtra"]
    v = dict(
        Lw=W.L,
        Aw=W.A,
        Lh=W.h,
        Lsl=W.sl,
        margin=U.margin,
        outer=W.d + 2 * U.build,
        length=n * U.length * 1e3,
        Z0=U.Z,
        fs=U.fs,
    )
    # primary starts with n washers and n input coils. Append only connected
    # local blocks. Stray couplings given per terminal are checked at K below.
    main_fl = None
    for x, k, name, mode, scope in [
        ("f", f, "FL", cfg.fl, cfg.fl_scope),
        ("c", j, "CL", cfg.cl, cfg.cl_scope),
    ]:
        v["margin" + name] = v["fs" + name] = None
        if mode in ("manual", "off"):
            if mode == "manual" and not {"L" + name, "Ms" + name, "Mt" + name} <= ports.keys():
                raise ValueError("手动端口须给出 L、Ms、Mt 三项 " + name)
            if mode == "off" and any(key.endswith(name) for key in ports):
                raise ValueError(name + " 已停用")
            K[k, k] = 1
            continue
        main = mode in ("main", "outer", "direct")
        count = p["nPath"] if mode == "transformer" else n
        B = W if main else washer(x, "square", cfg.geometry, p, notes)
        V = coil(x, B, p, cfg, notes, U.build if mode == "outer" else 0)
        v["margin" + name] = V.margin
        v["fs" + name] = V.fs
        z = signs(ports, name + "_sign", count, np.ones(count)).copy()
        if scope == "first":
            z[1:] = 0
        # In "first" mode the unwound holes still exist, but their coils do not.
        m = 1 if scope == "first" else count
        label = name + " Mpair" + x
        windings = winding_block(V, p["Mpair" + x], m, label)
        if main:
            links = np.zeros((len(primary), m))
            links[:n] = np.eye(n, m) * V.M
            via_input = shared(U, V, W, cfg)
            links[n : 2 * n] = np.eye(n, m) * via_input
            if main_fl is not None:
                other, direction = main_fl
                via_fl = shared(other, V, W, cfg)
                links[2 * n :] = np.eye(len(primary) - 2 * n, m) * via_fl
                K[f, j] = K[j, f] = via_fl * (direction @ z)
                label = "FL Mpairf 与 CL Mpairc"
            primary = coupled_block(primary, links, windings, label + " 与主孔、输入")
            if name == "FL":
                main_fl = V, z
        else:
            aux = np.full((count, count), p.get("Maux" + x, 0), dtype=float)
            np.fill_diagonal(aux, B.L)
            check_matrix(aux, name + " 辅助孔 Maux" + x)
            local = coupled_block(aux, np.eye(count, m) * V.M, windings, label + " 与辅助孔")
            if mode == "suspended":
                sus = p["kSus"] * sqrt(B.L * W.L)
                links = np.zeros((len(primary), len(local)))
                links[:n, :n] = np.eye(n) * sus
                primary = coupled_block(primary, links, local, label + " 悬挂孔与主孔、输入")
        # Reversing windings is a sign congruence. Apply the signs exactly once.
        K[k, k] = z[:m] @ windings @ z[:m]
        if mode == "transformer":
            K[i, i] += aux.sum()
            K[k, i] = K[i, k] = V.M * z.sum()
        elif mode == "suspended":
            t = slice(b + 3, None)
            K[t, t] = aux
            K[k, t] = K[t, k] = V.M * z
            K[t, :b] = sus * P
            K[:b, t] = K[t, :b].T
        else:
            if mode == "aux":
                K[:b, :b] += P.T @ aux @ P
            K[k, :b] = K[:b, k] = V.M * z @ P
            if main:
                K[k, i] = K[i, k] = via_input * (S @ z)
        K[k, :b] += p["Mstray" + x]
        K[:b, k] = K[k, :b]
        K[k, i] += p["Minput" + x]
        K[i, k] = K[k, i]
    check_matrix(K, "支路")
    # Replace branch currents by total SQUID current and b-1 free circulating currents.
    X = np.zeros((size, size))
    X[:b, 0] = 1 / b
    X[b : b + 3, 1:4] = np.eye(3)
    if b > 1:
        X[: b - 1, 4 : b + 3] = np.eye(b - 1)
        X[b - 1, 4 : b + 3] = -1
    if size > b + 3:
        X[b + 3 :, b + 3 :] = np.eye(n)
    raw = X.T @ K @ X
    G, H = eliminate(raw, X.T @ a, 4)
    G[0, 0] += p["Lj"]
    before = G.copy()
    for key, h, l, mul in [("L", 0, 0, 1), ("Li", 1, 1, 1000), ("Mi", 0, 1, 1), ("Mfc", 2, 3, 1)] + [
        (key + name, r, k, mul)
        for name, k in [("FL", 2), ("CL", 3)]
        for key, r, mul in [("L", k, 1000), ("Ms", 0, 1), ("Mt", 1, 1)]
    ]:
        if key in ports:
            G[h, l] = G[l, h] = ports[key] * mul
    if "Mfc" in ports and "off" in (cfg.fl, cfg.cl):
        raise ValueError("反馈绕组未安装，不能设置 Mfc")
    check_matrix(G, "开路端口")
    L, Mi = G[0, :2]
    Li = G[1, 1]
    if abs(Mi) < 1e-10 * sqrt(L * Li):
        raise ValueError("输入互感抵消")
    if cfg.pickup == "external":
        lp, ap = p["Lp"], p["Ap"]
        if lp is None:
            lp = Li / 1000
            notes.append("外接 Lp 未指定，按当前输入自感匹配 Lp = Li，引线电感另计。")
        if ap is None:
            notes.append("外接 Ap 未知，系统面积、磁场换算、磁场噪声及场量程留空。")
        v["wpick"] = None
    else:
        d, D = p["dp"], p["Dp"]
        if D <= d:
            raise ValueError("Pickup 外尺寸必须大于内尺寸")
        v["wpick"] = (D - d) / 2
        if cfg.pickup == "square":
            ratio = d / v["wpick"]
            lp, ap = pickup.inductance(d, ratio), pickup.area(d, D)
            if not pickup.MIN_X <= ratio <= pickup.MAX_X:
                notes.append("方环比例超出薄膜表范围。")
        else:
            lp, ap = ring("circle", d, D)
        lp = ports.get("Lp", lp * 0.001)
        ap = ports.get("Ap", ap)
        notes.append("片上单匝按孤立理想薄膜估计，未模拟邻近屏蔽和引线开口。")
    G[1, 1] += 1000 * (lp + p["Llead"])
    H[0] = ports.get("As", H[0])
    if ap is not None:
        H[1] += ap * (1 if cfg.reverse else -1)
    Lt = G[1, 1]
    order = [0, 2, 3, 1]
    locked, area = eliminate(G[np.ix_(order, order)], H[order], 3)
    check_matrix(locked, "闭合端口")
    A = ports.get("A", abs(area[0])) if ap is not None else None
    if A is not None and A <= 1e-12 * max(1e-10, abs(H[0]), abs(H[1] * Mi / Lt)):
        raise ValueError("系统场响应抵消")
    if ap is not None and abs(area[0]) < 0.1 * (abs(H[0]) + abs(H[1] * Mi / Lt)):
        notes.append("直接场与变压器响应强烈抵消。")
    for k, name, mode in [(2, "FL", cfg.fl), (3, "CL", cfg.cl)]:
        m = locked[0, k - 1]
        vals = [
            G[k, k] * 0.001,
            locked[k - 1, k - 1] * 0.001,
            G[0, k],
            G[1, k],
            m,
            PHI0 * 1e18 / abs(m) if abs(m) > 1e-10 else None,
        ]
        for key, value in zip(["L", "Le", "Ms", "Mt", "M", "I"], vals):
            v[key + name] = None if mode == "off" else value
    if cfg.lock == "measured":
        if ports.get("Mf", 0) <= 0:
            raise ValueError("实测反馈须给出加载后的 |Mf|，单位 pH")
        Mf = ports["Mf"]
        notes.append("采用加载后的实测 |Mf|，仅适用于对应负载，绕组估算另列。")
    else:
        if "Mf" in ports:
            raise ValueError("使用净 Mf 须选择实测净互感模式")
        Mf = abs(v["M" + cfg.lock]) if cfg.lock != "none" else None
    if Mf is None:
        notes.append("未指定工作反馈，FLL 与量程留空。")
    elif Mf <= 1e-10:
        raise ValueError("所选反馈抵消，无法锁定")
    if cfg.lock == "CL" and (v["MsCL"] or H[0]):
        notes.append("CL 存在直接反馈或直接拾场，锁定 SQUID 磁通不保证输入电流恒定。")
    if cfg.fl == "outer" and p["Nf"] != 1:
        notes.append("外侧多匝是对单匝版图的扩展估计，请核实覆盖。")
    if cfg.cl == "direct":
        notes.append("CL 标记为直耦 SQUID，不能按纯电流锁定解释。")
    if cfg.fl == "suspended":
        notes.append("悬挂孔按独立超导闭环消元，需有实测或提取的主孔耦合。")
    if cfg.geometry == "film":
        notes.append("有限缝采用项目理想闭合桥拟合。多层、辅助孔和反馈互感须按实际版图核实。")
    if cfg.fl in ("main", "outer") or cfg.cl == "direct":
        notes.append("同孔反馈采用共享缝能量推算互感，未建模层间微带串扰。")
    if cfg.winding == "turns":
        notes.append("逐匝覆盖为一维均匀缝能量估计，未经三维提取校准。")
    cp = ports.get("Cp", (U.cap / 8 + 0.5 * p["Cgp"]) * b / s)
    v.update(
        L=L,
        Mi=Mi,
        Li=Li / 1000,
        ki=abs(Mi) / sqrt(L * Li),
        Ii=PHI0 * 1e18 / abs(Mi),
        Mf=Mf,
        Ldc=locked[0, 0],
        Lp=lp,
        Ap=ap,
        Lt=Lt / 1000,
        A=A,
        As=H[0],
        At=H[1] if ap is not None else None,
        Asigned=area[0] if ap is not None else None,
        loadRatio=(lp + p["Llead"]) * 1000 / Li,
        Cp=cp,
    )
    diag = dict(
        branch_pH=K.tolist(),
        before_override_pH=before.tolist(),
        loaded_pH=G.tolist(),
        reduced_pH=locked.tolist(),
        field_mm2=[H[0], v["At"], *H[2:]],
        lp_auto=cfg.pickup == "external" and p["Lp"] is None,
        ap_missing=ap is None,
        input_sign=S.tolist(),
        field_sign=F.tolist(),
        ports="SQUID, input, FL, CL. Off ports use uncoupled 1 pH placeholders only in matrix.",
        slit_fit_clipped=any("限幅" in t for t in notes),
    )
    return v, diag


def resolve(inputs, config):
    if set(inputs) - BASE.keys():
        raise ValueError("非独立量或未知输入 " + str(set(inputs) - BASE.keys()))
    p = {}
    for key in independent_inputs(config):
        raw = inputs.get(key, BASE[key])
        if key in ("Lp", "Ap") and (raw is None or raw == ""):
            p[key] = None
            continue
        if raw is None:
            raise ValueError("缺少输入 " + key)
        x = float(raw)
        if not isfinite(x) and not (key == "Rd" and x == inf):
            raise ValueError("非有限数 " + key)
        if key not in SIGNED and (x < 0 or x == 0 and key not in NONNEG):
            raise ValueError("超出正值范围 " + key)
        if key in INTEGER:
            if not x.is_integer() or x > (32 if key == "nPath" else 100000):
                raise ValueError(key + " 必须是有效正整数")
            x = int(x)
        p[key] = x
    if min(p["er"], p["fringe"]) < 1 or p["derate"] > 1 or abs(p.get("kSus", 0)) >= 1:
        raise ValueError("介质、降额或耦合系数越界")
    if config.rdyn_ohm is not None and not isfinite(config.rdyn_ohm):
        raise ValueError("动态电阻非有限")
    notes = []
    v, diag = network(p, config, notes)
    area = p["jx"] * p["jy"]
    I = area * p["Jc"] * 0.01
    C = area * p["cs"] + p["Cadd"]
    r = p["R"]
    beta = 2e-18 * I * v["L"] / PHI0
    s = v["Li"] / v["Lt"] * v["ki"] ** 2 * beta
    le = v["Li"] * (1 - v["ki"] ** 2 * s / (6 + 2 * beta + s))
    op = 0.3 * I * r * 1e-15 / PHI0
    length = PERIMETER[config.shape] * (p["d"] + 2 * (p["D"] - p["d"]) / 3)
    fw = c * 1e-3 / (2 * length * sqrt(p["er"] * (1 + (p["lw"] + p["li"]) / p["h"])))
    z = 2 * pi * v["fs"] * 1e9
    if config.damping:
        term = complex(p["Rx"] + p["ESR"], z * p["ESL"] * 1e-9 - 1 / (z * p["Cx"] * 1e-12))
    rh = p["RhSheet"] * p["lh"] / p["wh"] if config.heater else None
    v.update(
        wp=(p["D"] - p["d"]) / 2,
        T=4.2,
        I0=I,
        Ic2=2 * I,
        C=C,
        Rhalf=r / 2,
        blBare=beta,
        bl=2e-18 * I * v["Ldc"] / PHI0,
        bc=2 * pi * I * r * r * C * 1e-21 / PHI0,
        gamma=2 * pi * KB * 4.2 / (I * 1e-6 * PHI0),
        LiEff=le,
        CpRatio=v["Cp"] * 1000 / C if C else None,
        fop=op,
        fw=fw,
        lowRatio=op / (4 * v["fs"]),
        highRatio=fw / (4 * op),
        fLC=1e3 / (2 * pi * sqrt(v["L"] * v["Cp"])) if v["Cp"] else None,
        fRC=1e-6 / (2 * pi * sqrt((le + p["ESL"]) * p["Cx"] * 1e-21)) if config.damping else None,
        Qr=sqrt(1e3 * (le + p["ESL"]) / p["Cx"]) / (p["Rx"] + p["ESR"]) if config.damping else None,
        reflection=abs((term - v["Z0"]) / (term + v["Z0"])) if config.damping else None,
        Itrace=p["Jwire"] * p["wi"] * p["ti"] * 0.01 * p["derate"],
        Rh=rh,
        Iheat=min(sqrt(p["Ph"] * 1000 / rh), p["Jh"] * p["wh"] * p["th"] * 0.01)
        if config.heater
        else None,
    )
    if min(v["lowRatio"], v["highRatio"]) <= 1:
        notes.append("未满足 4fs < fop < fw/4 的长线设计建议，请复核谐振。")
    if config.damping and not 2 <= v["Qr"] <= 4:
        notes.append("Rx-Cx 集总 Q 估计超出 2–4，未计入噪声动力学。")
    if not all(x is None or isfinite(x) for x in v.values()):
        raise ValueError("网络求值出现非有限量")
    v = {k: float(x) if x is not None else None for k, x in v.items()}
    return p | v, v | {"_notes": notes, "_diag": diag}
