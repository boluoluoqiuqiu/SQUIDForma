"""One result, two compact tables. Display conversions never change the model."""
from .basis import H
from .parameters import SPEC

PANELS = (
    (
        "结与工作点",
        (
            ("size", "单结尺寸", "长 × 宽", "µm"),
            ("area", "单结面积", "Aⱼ", "µm²"),
            ("Ic2", "双结临界电流", "2I₀", "µA"),
            ("I0", "单结临界电流", "I₀", "µA"),
            ("gamma", "热涨落参数", "Γ", "1"),
            ("L", "裸电感", "Lₛ", "pH"),
            ("Ldc", "屏蔽电感", "Ldc", "pH"),
            ("R", "单结分流电阻", "Rⱼ", "Ω"),
            ("blBare", "裸电感调制参数", "βL", "1"),
            ("bl", "屏蔽后调制参数", "βL,dc", "1"),
            ("bc", "结阻尼参数", "βc", "1"),
            ("Vpp", "峰峰电压摆幅", "ΔVpp", "µV"),
            ("Vphi", "传递系数", "|∂V/∂Φ|", "µV/Φ₀"),
        ),
    ),
    (
        "线圈、噪声与辅助电路",
        (
            ("LFL", "FL 自感", "LFL", "nH"),
            ("LCL", "CL 自感", "LCL", "nH"),
            ("Li", "输入自感", "Lᵢ", "nH"),
            ("IFL", "FL 反馈灵敏度", "1/MFL", "µA/Φ₀"),
            ("ICL", "CL 反馈灵敏度", "1/MCL", "µA/Φ₀"),
            ("Ii", "输入灵敏度", "1/Mᵢ", "µA/Φ₀"),
            ("F", "本征磁通噪声", "√SΦ", "µΦ₀/√Hz"),
            ("InFlux", "本征输入电流噪声", "√Sᵢ", "pA/√Hz"),
            ("Ecoupled", "耦合能量分辨率", "ε", "J/Hz"),
            ("Rh", "加热器电阻", "RH", "Ω"),
            ("Rx", "输入阻尼电阻", "Rx", "Ω"),
            ("Cx", "串联电容", "Cx", "pF"),
            ("Z0", "微带特性阻抗", "Z₀", "Ω"),
        ),
    ),
)
KEYS = {k for _, rows in PANELS for k, *_ in rows}
MARKED = (KEYS & SPEC.keys()) | {"jx", "jy", "Fs", "Bs", "BmaxA", "InSystem"}
NOTES = {
    "size": "单个约瑟夫森结的有效长度 × 宽度，分别对应 jx、jy。",
    "area": "单个结的有效面积 Aⱼ = jx × jy。",
    "Ic2": "两个相同结的名义临界电流之和 2I₀。单结电流 I₀ 用于计算 Γ、βL 和 βc。",
    "L": "Ls 为未受拾取回路屏蔽的 SQUID 总电感，完整表中记作 L。",
    "blBare": "βL = 2I₀Ls / Φ₀，按裸电感计算，用于对照器件参数表。",
    "bl": "βL,dc = 2I₀Ldc / Φ₀，按屏蔽电感计算，用于工作点模型。",
    "Vpp": "经验公式按正弦曲线估算峰峰摆幅，Langevin 模式取模拟电压曲线的峰峰值。",
    "Vphi": "工作点的局部电压对磁通斜率绝对值，与峰峰摆幅区分。",
    "F": "本征白磁通噪声幅度谱密度，含读出噪声的系统值另列为 Fs。",
    "InFlux": "√Sᵢ = √SΦ / |Mᵢ|，使用本征磁通噪声。系统值见完整性能表 InSystem。",
    "Ecoupled": "ε = SΦ / (2kᵢ²Ls)，用本征磁通噪声的功率谱和裸电感。此处单位 J/Hz，完整表以普朗克常数 h 为单位。",
    "Ii": "产生一个磁通量子的输入电流 Φ₀ / |Mᵢ|。",
    "IFL": "产生一个磁通量子的 FL 电流，等于 Φ₀ / |MFL|，按加载后的净互感计算。",
    "ICL": "产生一个磁通量子的 CL 电流，等于 Φ₀ / |MCL|，按加载后的净互感计算。",
}


def tolerance_count(rank):
    within = rank.get("within") if rank else None
    return f"{sum(within)}/{len(within)}" if within else "—"


def key_value(v, k):
    if k == "size":
        return f"{v['jx']:.8g} × {v['jy']:.8g}"
    if k == "area":
        return v["jx"] * v["jy"]
    if k == "Ecoupled":
        return v[k] * H
    return v.get(k)
