"""User units at the API boundary. All dimensional keys have explicit units."""
from dataclasses import dataclass, field as dc_field
from math import inf
import numpy as np

TOPO = {
    "single": (1, 1),
    "parallel2": (1, 2),
    "series2": (2, 1),
    "parallel4": (1, 4),
    "series2_parallel2": (2, 2),
}
OPTIONS = {
    "topology": ("主回路", dict(zip(TOPO, ["单 washer", "双并联", "双串联", "四并联", "两串两并"]))),
    "shape": ("主孔及外形", {"square": "正方形", "circle": "圆形", "octagon": "正八边形"}),
    "pickup": ("单匝拾取", {"square": "片上正方形", "circle": "片上圆形", "external": "外接单匝（可匹配）"}),
    "fl": (
        "FL 耦合",
        {
            "aux": "串入辅助孔",
            "outer": "输入线圈外侧",
            "main": "主孔独立层",
            "suspended": "悬挂闭环",
            "manual": "提取端口",
            "off": "无 FL",
        },
    ),
    "cl": ("CL 耦合", {"transformer": "输入辅助孔", "manual": "提取端口", "direct": "直耦主孔（非纯 CL）", "off": "无 CL"}),
    "lock": ("工作反馈", {"FL": "FL 磁通锁定", "CL": "CL 电流锁定", "none": "未校准 · 无量程", "measured": "实测净互感"}),
    "geometry": ("孔与缝", {"film": "薄膜估计", "handbook": "手册宽垫圈", "legacy": "方形垫圈近似（历史版）"}),
    "winding": ("狭缝耦合", {"uniform": "手册全覆盖", "turns": "逐匝覆盖估计"}),
    "field": ("直接场响应", {"balanced": "单孔正向 / 多孔对消", "shielded": "忽略直接场", "aligned": "全部同向"}),
    "fl_scope": ("FL 绕组分布", {"all": "全部串联", "first": "仅首孔"}),
    "cl_scope": ("CL 绕组分布", {"all": "全部串联", "first": "仅首孔"}),
    "grounded": ("输入边界", {True: "接地", False: "悬浮"}),
    "cp_penalty": ("Cp 噪声情景", {False: "仅报告风险", True: "估计退化"}),
    "damping": ("输入 RC 阻尼", {True: "计算阻尼支路", False: "不计算"}),
    "heater": ("加热器", {True: "计算电阻与载流上限", False: "不计算"}),
    "reverse": ("Pickup 方向", {False: "正向响应", True: "反向响应"}),
}


def port_value(key, value):
    """Snapshot real port data at the float64 precision used by the network."""
    ndim = 2 if key in ("Mww", "Mii") else 1 if key.endswith("_sign") else 0
    try:
        data = np.asarray(value)
        if data.dtype.kind not in "iuf" or data.ndim != ndim or np.ma.is_masked(value):
            raise ValueError
        data = data.astype(float, copy=False)
        if not np.isfinite(data).all():
            raise ValueError
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{key} 端口需有限实数，维数应为 {ndim}") from exc
    return data.tolist()


@dataclass(frozen=True)
class Config:
    topology: str = "parallel2"
    shape: str = "square"
    pickup: str = "square"
    fl: str = "aux"
    cl: str = "transformer"
    lock: str = "FL"
    geometry: str = "film"
    winding: str = "uniform"
    field: str = "balanced"
    fl_scope: str = "all"
    cl_scope: str = "all"
    grounded: bool = True
    cp_penalty: bool = False
    reverse: bool = False
    rdyn_ohm: float | None = None
    source: str = ""
    # Optional extracted port values and directed local couplings, see docs.
    ports: dict = dc_field(default_factory=dict)
    damping: bool = True
    heater: bool = True

    def __post_init__(self):
        for key, (_, opts) in OPTIONS.items():
            if getattr(self, key) not in opts:
                raise ValueError("未知模式 " + key)
        if self.geometry == "legacy" and self.shape != "square":
            raise ValueError("历史近似仅适用于方形垫圈")
        if self.lock in ("FL", "CL") and getattr(self, self.lock.lower()) == "off":
            raise ValueError("工作反馈端口未安装")
        if not isinstance(self.ports, dict):
            raise ValueError("ports 必须为字典")
        if not all(isinstance(k, str) for k in self.ports):
            raise ValueError("端口名必须为字符串")
        object.__setattr__(self, "ports", {k: port_value(k, v) for k, v in self.ports.items()})


BASE = {}
SPEC = {}


def add(g, k, label, unit, value):
    BASE[k] = value
    SPEC[k] = (g, label, unit)


def group(g, rows):
    for k, label, unit, v in rows:
        add(g, k, label, unit, v)


group(
    "主垫圈",
    [
        ("d", "孔尺寸", "µm", None),
        ("D", "外尺寸", "µm", None),
        ("a", "缝宽", "µm", 2.5),
        ("Lj", "公共结桥寄生", "pH", 10),
        ("LwAdd", "每孔附加电感", "pH", 0),
        ("Mww", "孔间有向互感", "pH", 0),
    ],
)
group(
    "输入与介质",
    [
        ("Ni", "每孔输入匝数", "匝", None),
        ("wi", "线宽", "µm", 3),
        ("si", "线距", "µm", 3),
        ("gi", "起绕间隙", "µm", 3),
        ("ri", "最小留边", "µm", 2),
        ("Mii", "每对输入绕组互感", "pH", 0),
        ("LiAdd", "输入串联附加电感", "nH", 0),
        ("h", "介质厚度", "nm", 360),
        ("er", "相对介电常数", "1", 3.9),
        ("fringe", "边缘因子", "1", 1.3),
        ("lw", "垫圈穿透深度", "nm", 90),
        ("li", "线圈穿透深度", "nm", 90),
        ("tw", "垫圈膜厚", "nm", 400),
        ("ti", "线圈膜厚", "nm", 400),
        ("Cgp", "每孔地电容", "pF", 0),
        ("Jwire", "走线临界电流密度", "MA/cm²", 8),
        ("derate", "走线降额系数", "1", 0.6),
    ],
)
group(
    "Pickup",
    [
        ("dp", "拾取内尺寸", "µm", 2400),
        ("Dp", "拾取外尺寸", "µm", 3000),
        ("Lp", "拾取自感", "nH", None),
        ("Ap", "拾取磁有效面积", "mm²", None),
        ("Llead", "外部引线电感", "nH", 0),
        ("AtExtra", "输入回路额外有向面积", "mm²", 0),
    ],
)
for x, g, n, d, D in [("f", "FL", 5, 30, 130), ("c", "CL", None, None, None)]:
    group(
        g,
        [
            (k + x, name, u, v)
            for k, name, u, v in [
                ("N", "每处匝数", "匝", n),
                ("w", "线宽", "µm", 3),
                ("s", "线距", "µm", 3),
                ("g", "起绕间隙", "µm", 3),
                ("r", "最小留边", "µm", 2),
                ("d", "辅助方孔内径", "µm", d),
                ("D", "辅助方孔外径", "µm", D),
                ("a", "辅助缝宽", "µm", 2.5),
                ("Ladd", "每个辅助孔附加电感", "pH", 0),
                ("Mpair", "绕组间有向互感", "pH", 0),
                ("Maux", "辅助孔间有向互感", "pH", 0),
                ("Mstray", "额外直达 SQUID 互感", "pH", 0),
                ("Minput", "额外耦合输入回路", "pH", 0),
            ]
        ],
    )
add("FL", "kSus", "悬挂孔与主孔耦合", "1", 0.2)
add("CL", "nPath", "输入辅助孔个数", "个", 2)
group(
    "结与读出",
    [
        ("jx", "单结长", "µm", 4),
        ("jy", "单结宽", "µm", 4),
        ("Jc", "临界电流密度", "A/cm²", 100),
        ("cs", "单位面积电容", "fF/µm²", 40),
        ("Cadd", "单结附加电容", "fF", 0),
        ("R", "单结分流电阻", "Ω", 4),
        ("Rd", "环路阻尼，开路 inf", "Ω", inf),
        ("en", "读出电压噪声", "nV/√Hz", 0.33),
        ("in", "读出电流噪声", "pA/√Hz", 6.45),
        ("Rf", "反馈电阻", "Ω", 500),
        ("Vadc", "采集卡噪声", "nV/√Hz", 1),
        ("Vmax", "单侧输出限幅", "V", 1.25),
    ],
)
group(
    "阻尼与加热器",
    [
        ("Rx", "输入阻尼电阻", "Ω", None),
        ("Cx", "串联电容", "pF", None),
        ("ESR", "电容等效串阻", "Ω", 0),
        ("ESL", "电容等效串感", "nH", 0),
        ("RhSheet", "加热器方阻", "Ω/□", 1),
        ("lh", "加热器长", "µm", None),
        ("wh", "加热器宽", "µm", None),
        ("th", "加热器膜厚", "nm", 100),
        ("Ph", "功耗上限", "mW", 350),
        ("Jh", "电流密度上限", "MA/cm²", 2),
    ],
)
INTEGER = {"Ni", "Nf", "Nc", "nPath"}
SIGNED = {k for k in BASE if k.startswith("M")} | {"AtExtra", "kSus"}
NONNEG = set("Lj LwAdd LiAdd Llead Cgp lw li Cadd cs en in gi gf gc ri rf rc Laddc Laddf ESR ESL".split())


def independent_inputs(config=Config()):
    drop = set(("dp", "Dp") if config.pickup == "external" else ("Lp", "Ap"))
    for x, mode in [("f", config.fl), ("c", config.cl)]:
        if mode in ("off", "manual"):
            drop.update(k for k, (g, *_) in SPEC.items() if g == ("FL" if x == "f" else "CL"))
        if mode not in ("aux", "suspended", "transformer"):
            drop.update(k + x for k in ("d", "D", "a", "Ladd", "Maux"))
    if config.fl != "suspended":
        drop.add("kSus")
    if config.cl != "transformer":
        drop.add("nPath")
    if config.topology == "single":
        drop.update(["Mww", "Mii"])
    if not config.heater:
        drop.update(("RhSheet", "lh", "wh", "th", "Ph", "Jh"))
    if not config.damping:
        drop.update(("Rx", "Cx", "ESR", "ESL"))
    if config.lock == "none":
        drop.update(("Rf", "Vmax", "Vadc"))
    return tuple(k for k in BASE if k not in drop)


# Output labels are shared by the UI, Excel and machine-readable exports.
def output(unit, **labels):
    for k, label in labels.items():
        SPEC[k] = ("结果", label, unit)


output(
    "pH",
    L="裸 SQUID 电感",
    Ldc="屏蔽电感",
    Lh="主孔电感",
    Lsl="主缝电感",
    Lw="单垫圈电感",
    Mi="输入互感（有向）",
    Mf="工作反馈互感绝对值",
    Mdyn="动态电阻等效互感",
)
output("nH", Li="输入端自感", Lt="变压器闭环电感", LiEff="手册屏蔽输入电感", Lf="热涨落电感")
output("mm²", A="磁有效面积", Aw="单垫圈面积", As="SQUID 直接面积", At="变压器有向面积", Asigned="有向系统面积")
output("µm", wp="垫圈线宽 / 缝长", wpick="拾取环线宽", margin="输入单侧余量", outer="输入外径")
output("mm", length="输入总线长")
output("µA", I0="单结临界电流", Ic2="两倍单结临界电流", Ib="偏置电流")
output("µA/Φ₀", If="工作反馈灵敏度", Ii="输入电流灵敏度")
output("pA/√Hz", InFlux="本征输入电流噪声", InSystem="系统输入电流噪声")
output("fT/√Hz", Bs="系统磁场白噪声", B="本征磁场白噪声", BminA="实际最小场", BminT="理论最小场", Badc="采集卡门槛")
output("µΦ₀/√Hz", Fs="系统磁通白噪声", F="本征磁通白噪声", fV="电压噪声折算", fI="电流噪声折算")
output("µV/Φ₀", Vphi="传递系数绝对值")
output("µT", BmaxA="实际单侧最大场", BmaxT="理论单侧最大场")
output("µV", Vs="可用摆幅", Vpp="峰峰摆幅", Vb="工作电压")
output("Ω", Z0="微带特性阻抗", Rdyn="动态电阻", Rhalf="双结并联电阻", Rmatch="匹配反馈电阻", Rh="加热器电阻")
output("nV/√Hz", Vn="本征电压噪声", Vn_fit="独立拟合电压噪声", noise_se="电压噪声标准误估计")
output("nT/Φ₀", BF="磁场换算")
output("Φ₀", Phit="理论单侧量程", Phia="实际单侧量程")
output("mV/Φ₀", Gt="理论增益", Ga="实际增益")
output("h", energy="本征能量分辨率", Es="系统能量分辨率", Ecoupled="耦合能量分辨率", Epickup="拾取端能量分辨率")
output(
    "1",
    bc="βc",
    bl="βL 屏蔽",
    blBare="βL 裸",
    gamma="Γ",
    gb="ΓβL",
    beff="动态 β",
    ki="输入耦合绝对值",
    match="增益比",
    loadRatio="负载 / Li",
    CpRatio="Cp / C",
    Qr="阻尼 Q 估计",
    lowRatio="fop / 4fs",
    highRatio="fw / 4fop",
    reflection="终端反射幅比",
)
output("√Hz", span="动态范围比")
output("fF", C="单结电容")
output("pF", Cp="等效寄生电容")
output("K", T="温度")
output("mA", Iload="锁定满量程输入电流估计", Itrace="降额输入电流", Iheat="加热器允许电流")
output("GHz", fs="单段输入谐振", fw="主垫圈谐振", fop="估计工作频率", fLC="LCp 谐振")
output("MHz", fRC="输入阻尼谐振")
for x in ["FL", "CL"]:
    for k, name, unit in [
        ("L", "端口自感", "nH"),
        ("Le", "加载后自感", "nH"),
        ("Ms", "直达互感", "pH"),
        ("Mt", "输入路径互感", "pH"),
        ("M", "净有向互感", "pH"),
        ("I", "反馈灵敏度", "µA/Φ₀"),
        ("margin", "单侧余量", "µm"),
        ("fs", "单段谐振", "GHz"),
    ]:
        SPEC[k + x] = ("结果", x + " " + name, unit)
