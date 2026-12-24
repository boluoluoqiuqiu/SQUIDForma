"""Parameter definitions and reversible identities. Display units at the API boundary."""
from dataclasses import dataclass
from math import atanh, tanh, hypot, inf, isclose, isfinite, log, pi, sqrt, tan

from . import slit as slot, pickup as square_pickup
from .fll import FLL_DEFAULTS, FLL_KEYS
from scipy.constants import Boltzmann as KB, h as H, e as E, mu_0 as MU0

PHI0 = H / (2 * E)
HB = "Clarke & Braginski (eds.), The SQUID Handbook, Vol. I (2004)"
DR = "Drung, Knappe & Koch, Theory for the multiloop dc superconducting quantum interference device magnetometer and experimental verification (1995)"
SC = "Schmelz, Development of a high sensitive receiver system for transient electromagnetics (2014)"
RCSJ = f"{HB}, pp. 44–46, Eqs. (2.35)–(2.39)"
LAN = f"{HB}, pp. 53–56, §2.2.3.2"
READ = f"{HB}, pp. 137–138, Eqs. (4.12)–(4.13); {SC}, p. 16, Eq. (2.15), pp. 42–43, §5.3"
ZENG = "曾佳《超导量子干涉器件设计与噪声机理研究》(2014)，印刷 pp.15–16，式 (2.36)–(2.40)"
SLIT_REF = "Drung (2016), pp.9–10, 式 (11) 前的共面线解。有限缝修正为本项目薄膜拟合，见 docs/模型与搜索.md"
POLYGON = "Drung, Introduction to Nb-Based SQUID Sensors (2016), pp.8–9, Fig.4, Eqs.(7)–(10)"
PICKUP = POLYGON + "。方环系数用项目三档理想薄膜网格外推修正，见模型与搜索。"
DC = "Suzuki & Okabe (1995), p.2174, Fig.5, Eq.(18)；带互感时按 Gerra pp.31–34 电感矩阵消元推导，见模型与搜索"
GEO = f"{HB}, pp.45, 177–178, 183–184 Table 5.1, p.189 Eqs.(5.2)–(5.8)"
LINE = GEO + "；将单垫圈上覆线圈模型用于反馈，非闭合超导输入回路"
BAND = f"{HB}, pp. 53–59, §2.2.3.2"
DAMPING = f"{DR}, p. 4092, §IV, Eqs. (13)–(17)"
FLL_REF = f"{HB}, pp. 129–130, §4.2.1; {SC}, p. 61, §6.2"
FLL_RULE = FLL_REF + "。三倍门槛为本项目设计要求。两侧使用相同频段的单边白噪声幅度谱密度。"
HANDBOOK_DOMAIN = {"bl": (0.5, 5.2), "gb": (0.0, 1.25), "gamma": (0.0, 1.0), "bc": (0.0, 1.0)}
LANGEVIN_DOMAIN = {"bl": (0.012, 25.0), "gamma": (0.0, 1.0), "bc": (0.0, 2.0)}
MAX_DAMPING_RATIO = 30.0


def effective_beta(beta, damping_ratio, normalized_voltage):
    """Magnitude of jωL || Rd, expressed as the equivalent screening parameter."""
    if damping_ratio == 0 or beta == 0:
        return beta
    return beta / hypot(1.0, pi * beta * damping_ratio * abs(normalized_voltage))


@dataclass(frozen=True)
class Parameter:
    label: str
    symbol: str
    unit: str
    meaning: str
    formula: str
    source: str

    @property
    def heading(self):
        return f"{self.label}  {self.symbol}"


def p(label, symbol, unit, meaning, formula, source):
    return Parameter(label, symbol, unit, meaning, formula, source)


DESIGN = {
    "T": p("温度", "T", "K", "结及片上阻尼电阻的共同噪声温度。", "", RCSJ),
    "d": p("内孔尺寸", "d", "µm", "垫圈正方形内孔边长，内外轮廓同心。", "d = D − 2w", GEO),
    "D": p("外轮廓尺寸", "D", "µm", "垫圈外边长。", "D = d + 2w", GEO),
    "wp": p("垫圈线宽 / 缝长", "w", "µm", "单侧径向宽度。假定直缝从内孔延伸至外边。", "w = (D − d)/2", ZENG),
    "a": p("狭缝宽度", "a", "µm", "缝宽小于开口侧可用长度，宽缝会降低近似精度。", "", ZENG),
    "Lj": p("结引线寄生电感", "Lⱼₚ", "pH", "只填并联节点至结的公共串联寄生。已含在提取总量中的部分勿重复计入。", "", GEO),
    "L": p(
        "SQUID 等效电感",
        "L",
        "pH",
        "可在模型页改用外部总电感，覆盖时不再叠加寄生或动能项。",
        "L = Lj + L∥，或输入完整等效 L",
        DC,
    ),
    "Nf": p("反馈线圈匝数", "Nf", "个", "顶层反馈线圈的完整匝数，正整数。", "", LINE),
    "wf": p("反馈线宽", "wf", "µm", "每匝金属线的径向宽度。", "", LINE),
    "sf": p("反馈匝间净距", "sf", "µm", "相邻金属边缘之间的净空，单匝时无匝间距贡献。", "", LINE),
    "gap": p("首匝内退距离", "g", "µm", "从孔外沿到首匝金属内沿，0 表示贴边起绕。", "", LINE),
    "reserve": p("外侧最小留边", "m₀", "µm", "最外匝金属边至垫圈外沿应保留的最小距离。0 仍禁止越界。", "m ≥ m₀ ≥ 0", "版图硬约束"),
    "h": p("层间介质厚度", "hᵢ", "nm", "反馈金属与垫圈之间的绝缘介质净厚，区别于金属膜厚。", "", LINE),
    "er": p("介质相对介电常数", "εr", "1", "用于局部微带参数。", "", LINE),
    "fringe": p("电场边缘因子", "K", "1", "由工艺确定，典型 1.1–1.6。", "C′ = ε₀ εr wf K/hᵢ", LINE),
    "Mf": p("有效反馈互感", "|Mf|", "pH", "手动值为完整系统的幅值，适用于其他绕组，不再乘权重。", "|ηw Mfw + ηp Mfp|，或输入 |Mf|", DC),
    "jl": p("单结长度", "ℓJJ", "µm", "矩形有源结长度，默认锁定正方形。", "", f"{SC}, p. 37, §5.2"),
    "jw": p("单结宽度", "wJJ", "µm", "矩形有源结宽度。", "", f"{SC}, p. 37, §5.2"),
    "Jc": p(
        "临界电流密度",
        "Jc",
        "A/cm²",
        "单结的临界电流密度。",
        "I₀ = Jc · ℓJJ · wJJ，先统一单位",
        f"{SC}, pp. 37, 54, §§5.2, 5.7",
    ),
    "I0": p(
        "单结临界电流",
        "I₀",
        "µA",
        "两个对称结各自的临界电流，零外加磁通的理想 SQUID 总临界电流为 2I₀。",
        "I₀[µA] = 0.01 Jc[A/cm²] · ℓJJ[µm] · wJJ[µm]",
        f"{HB}, pp. 45–46, Eq. (2.40); {SC}, pp. 14, 37, Eq. (2.8), §5.2",
    ),
    "cs": p(
        "结单位面积电容",
        "cJJ",
        "fF/µm²",
        "工艺输入。有效总电容可由工艺面积模型或直接给定。",
        "C = cJJ · ℓJJ · wJJ",
        f"{SC}, pp. 30–33, §4.3; p. 37, §5.2",
    ),
    "C": p("单结电容", "C", "fF", "每个结的有效电容。", "C = cJJ · ℓJJ · wJJ", RCSJ),
    "R": p("单结分流电阻", "R", "Ω", "RCSJ 中的每结有效分流电阻。两个结的高偏置并联电阻为 R/2。", "", RCSJ),
    "Rd": p(
        "SQUID 电感并联阻尼",
        "R_damping",
        "Ω",
        "跨 SQUID 电感的物理电阻。仿真中留空或填写 inf 均为阻尼开路。有限值仅用于 Langevin，经验公式要求开路。",
        "",
        f"{HB}, p. 59, §2.2.3.2; {DR}, p. 4092, §IV",
    ),
    "gamma": p(
        "热噪声参数", "Γ", "1", "结的热能相对 Josephson 耦合能。", "Γ = 2πkBT/(I₀Φ₀)", f"{HB}, pp. 51–52, §2.2.3.1"
    ),
    "bl": p("屏蔽参数", "βL", "1", "对称 SQUID 归一化电感。", "βL = 2LI₀/Φ₀", f"{HB}, p. 46, §2.2.2, Eq. (2.39)"),
    "bc": p(
        "McCumber 参数",
        "βc",
        "1",
        "单结的惯性／阻尼参数。0 对应过阻尼 RSJ 极限。",
        "βc = 2πI₀R²C/Φ₀",
        f"{HB}, p. 46, §2.2.2, Eqs. (2.37)–(2.38)",
    ),
    "en": p("读出等效电压噪声", "e_in", "nV/√Hz", "输入折算到 SQUID 端的单边白噪声幅度谱密度。", "", READ),
    "in": p("读出等效电流噪声", "i_in", "pA/√Hz", "从 SQUID 偏置端注入的输入等效白噪声幅度谱密度。", "", READ),
}
DESIGN.update(
    {
        "Vadc": p(
            "采集卡最小电压",
            "e_ADC",
            "nV/√Hz",
            "采集卡最小可采集电压的单边幅度谱密度，折算到 FLL 输出端，填写乘三之前的正值。用户自行换算带宽，程序不再积分。示例 1 nV/√Hz。",
            "",
            FLL_RULE,
        ),
        "Vmax": p(
            "单侧最大输出", "U_max", "V", "距工作零点的线性输出余量。±1.25 V 填 1.25。若采集卡先削顶，填折算到同一节点的较小限值。", "", FLL_REF
        ),
        "Rf": p(
            "FLL 反馈电阻",
            "R_f",
            "Ω",
            "输出电压转换为反馈线圈电流的有效电阻，独立于结分流电阻和电感并联阻尼。示例 500 Ω。读出噪声输入应包含实际反馈网络噪声。",
            "",
            FLL_REF,
        ),
    }
)
OUTPUT = {
    "B": p(
        "本征磁场白噪声",
        "√S_B",
        "fT/√Hz",
        "均匀垂直磁场输入折算的 SQUID 本征白噪声幅度谱密度。",
        "√S_B = √S_Φ/Aeff",
        f"{HB}, pp.45, 52, 189",
    ),
    "F": p(
        "本征磁通白噪声",
        "√S_Φ",
        "µΦ₀/√Hz",
        "工作点的单边白磁通噪声。",
        "令 x=ΓβL，s_Φ=0.8(1+βL)[80x+(1+4x)^4.1−1]/40。开路经验用 S_Φ=s_ΦΦ₀³/(2πI₀R)。仿真用 S_Φ=S_V/|V_Φ|²。",
        f"{BAND}, Eqs. (2.49)–(2.50); {DAMPING}; {LAN}",
    ),
    "Vphi": p(
        "磁通—电压传递系数",
        "|V_Φ|",
        "µV/Φ₀",
        "固定偏置电流处磁通导数的绝对值。",
        "令 b=βL，x=Γb。经验 v_Φ=7.3 b^0.15 / {(1+b)[(80x)^0.4+0.35(4x)^2.5]}。仿真对工作点附近的平均电压做中心差分。SI 中 V_Φ=v_ΦI₀R/Φ₀。",
        f"{BAND}, Eqs. (2.47)–(2.48); {DAMPING}; {LAN}",
    ),
    "Rdyn": p(
        "动态电阻",
        "R_dyn",
        "Ω",
        "工作点处固定磁通的电压对偏置电流导数。",
        "R_dyn=∂V/∂I。经验读出折算可用实测值，默认开路取 R。仿真用平均电压中心差分。",
        f"{READ}; {DAMPING}; {LAN}",
    ),
    "A": p(
        "磁有效面积",
        "Aeff",
        "mm²",
        "均匀垂直场，按系统有向面积取幅值。外部值直接覆盖总面积。",
        "Aeff = |ηw Aw ± ηp Ap|，或外部系统面积。",
        DC,
    ),
    "A0": p(
        "无缝环磁有效面积",
        "A₀",
        "mm²",
        "均匀垂直场，未加入径向缝。q 为孔周长与 d 之比。",
        "γA qdD/4，γA=1−0.68/(d/w+2.07)^1.75。长度用 mm。",
        POLYGON,
    ),
    "Asl": p(
        "狭缝附加有效面积",
        "A_sl",
        "mm²",
        "有限直缝估算。局部屏蔽按零计，外部面积优先。",
        "aw+fA(w·d_eff−aw)，d_eff=π(a+2w)/[2K(k′)]，k=a/(a+2w)，fA 见模型文档，长度用 mm。",
        SLIT_REF,
    ),
    "BF": p("磁场／磁通换算", "B/Φ", "nT/Φ₀", "产生一个磁通量子的法向场。", "10⁹ Φ₀/Aeff[m²]", GEO),
    "Vs": p(
        "可用电压摆幅",
        "2δV",
        "µV",
        "经验模式仅作正弦居中估计。",
        "仿真 2 min(Vb−Vmin,Vmax−Vb)，经验约 |VΦ|Φ₀/π",
        f"{HB}, pp.128–129, Eq.(4.1)；{DAMPING}",
    ),
    "Vpp": p(
        "峰峰电压摆幅",
        "ΔV",
        "µV",
        "固定偏置电流下一周期内的最高电压减最低电压。对称双结也可能有偏离电压中点的工作点。",
        "ΔV=V_max−V_min。恒有 ΔV≥2δV。经验模式无完整曲线，按电压居中近似 ΔV≈2δV，只有 Langevin 独立求极值。",
        f"{HB}, p. 48, §2.2.2, Fig. 2.9; {DR}, pp. 4091–4092, §IV",
    ),
    "energy": p(
        "本征能量灵敏度",
        "ε",
        "h",
        "本征能量分辨率，以 Planck 常数为单位显示。",
        "ε=S_Φ/(2L)。开路经验等价于式 (2.53)。",
        f"{HB}, pp. 52–53, 59, Eq. (2.53); {DAMPING}",
    ),
    "Bs": p(
        "系统磁场白噪声",
        "√S_B,sys",
        "fT/√Hz",
        "包含读出输入等效电压、电流噪声。采集卡在 FLL 量程页单独比较，勿重复计入。",
        "√S_B,sys = √S_Φ,sys/Aeff",
        READ,
    ),
    "Fs": p(
        "系统磁通白噪声",
        "√S_Φ,sys",
        "µΦ₀/√Hz",
        "假定读出两项与本征噪声相互独立。",
        "S_Φ,sys = S_Φ + (e_in/|V_Φ|)² + (i_in R_dyn/|V_Φ|)²",
        READ,
    ),
    "Es": p("系统能量灵敏度", "ε_sys", "h", "按 SQUID 等效电感折算的系统能量分辨率。", "ε_sys = S_Φ,sys/(2L)", READ),
    "Vn": p(
        "本征电压白噪声",
        "√S_V",
        "nV/√Hz",
        "SQUID 端单边白电压噪声。",
        "经验用 S_V=S_Φ|V_Φ|²。仿真用连续电压块均值在低频的方差估计 s_V=2τ_block Var(v̄)，S_V=s_V I₀RΦ₀/(2π)。",
        f"{BAND}; {DAMPING}",
    ),
    "Vn_fit": p(
        "独立电压拟合交叉核对",
        "√S_V,fit",
        "nV/√Hz",
        "仅开路经验公式提供的独立电压噪声拟合，用于交叉核对。",
        "s_V≈0.62 βL⁻⁰·³(80ΓβL)⁰·²，S_V=s_V I₀RΦ₀/(2π)。",
        f"{HB}, pp. 57–58, Fig. 2.16(b)",
    ),
    "beff": p(
        "有效磁屏蔽参数",
        "β_eff",
        "1",
        "由 Josephson 频率下电感 L 和并联阻尼的阻抗幅值定义。开路时等于 βL。",
        "β_eff=βL/√[1+(2π|V_b|L/(Φ₀R_damping))²]。经验开路 β_eff=βL，仿真用时间平均 V_b。",
        DAMPING,
    ),
    "Mdyn": p("电流—磁通灵敏度", "M_dyn", "pH", "电流扰动等价的磁通扰动幅值。", "|M_dyn| = |R_dyn/V_Φ|", READ),
    "If": p("反馈电流周期", "ΔI_f", "µA/Φ₀", "产生一磁通量子所需反馈电流。", "ΔI_f = Φ₀/|M_f|", f"{HB}, pp.129–130, §4.2.1"),
    "Lh": p(
        "孔电感",
        "Lh",
        "pH",
        "理想屏蔽近似，x=d/w，r=d/D。",
        "Lh/μ₀ = 4d[ln(x+2.8)+0.875]/(2.07π)。",
        POLYGON + "；" + GEO,
    ),
    "Lsl": p(
        "狭缝电感",
        "Lsl",
        "pH",
        "局部地平面用输入值。以有限缝拟合修正共面线。",
        "Lsl=fL μ₀w K(k)/K(k′)，k=a/(a+2w)，k′=√(1−k²)。fL 见模型文档。",
        SLIT_REF,
    ),
    "Lk": p("附加动能电感", "Lk", "pH", "垫圈支路的动能项。指定完整 Lw 后不再相加。", "μ₀ λ² N□/t（薄膜极限）", f"{HB}, p.187, §5.3.2"),
    "Lgeo": p("系统电感估计", "Lest", "pH", "包括公共串联寄生，保留支路提取值。", "L∥ + Lj", DC),
    "Mgeo": p("系统反馈互感估计", "Mest", "pH", "按两条支路的带符号响应折算。", "|ηw Mfw + ηp Mfp|", DC),
    "outer": p("反馈最外尺寸", "Df", "µm", "最外匝金属外缘尺寸。", "d + 2[g + Nf wf + (Nf−1)sf]", "同心等距绕组几何"),
    "margin": p("反馈单侧余量", "m", "µm", "金属边至外沿的净空，不扣除要求留边。", "(D−Df)/2", "同心等距绕组几何"),
    "length": p(
        "反馈中线总长",
        "ℓf",
        "mm",
        "同心匝逐圈相加，不含跨接和引线。方形 q = 4。",
        "q Nf [d+2g+Nf wf+(Nf−1)sf] × 10⁻³",
        LINE,
    ),
    "Lfl": p(
        "反馈绕组局部自感", "LFL", "nH", "单垫圈紧耦合估算，h* 含所选穿透修正。", "Nf² (Lh+Lsl/3) + ℓf μ₀ h*/(wf+2h*)（SI）", LINE
    ),
    "kfl": p("局部几何耦合系数", "kFL,est", "1", "使用成套估计，不把外部互感和估算线圈自感混算。", "Mfw/√((Lh+Lsl+Lk) LFL)", LINE),
    "Z0": p("微带特性阻抗", "Z₀", "Ω", "局部无损线近似。", "√(L′/C′)", LINE),
    "fs": p("局部谐振估计", "fs", "GHz", "浮置端按半波长，接垫圈按四分之一波长，未纳入动态积分。", "1/[2ℓf√(L′C′)] 或其一半", LINE),
    "gb": p("热屏蔽参数积", "ΓβL", "1", "归一化热涨落与 SQUID 电感。", "ΓβL = L/(πL_F)", f"{HB}, pp. 51–52, 57, §2.2.3"),
    "Lf": p(
        "热涨落阈值电感", "L_F", "nH", "Handbook 热涨落阈值电感。", "L_F = (Φ₀/2π)²/(kBT)", f"{HB}, p. 51, §2.2.3.1"
    ),
    "Ib": p(
        "工作点偏置电流",
        "I_b",
        "µA",
        "Langevin 偏置扫描选出的工作点或用户指定的偏置。",
        "在所选 Φa/Φ₀ 扫描 |∂V/∂Φa|，或使用输入的 I_b/I₀。",
        LAN,
    ),
    "Vb": p("工作点电压", "V_b", "µV", "工作点端电压的时间平均。", "V_b = I₀R⟨(δ̇₁+δ̇₂)/2⟩", RCSJ),
    "fV": p("读出电压折算磁通噪声", "√S_Φ,e", "µΦ₀/√Hz", "读出等效电压噪声的磁通贡献。", "e_in/|V_Φ|", READ),
    "fI": p("读出电流折算磁通噪声", "√S_Φ,i", "µΦ₀/√Hz", "读出等效电流噪声的磁通贡献。", "i_in |R_dyn/V_Φ|", READ),
    "noise_se": p(
        "白噪声统计标准误",
        "SE_V",
        "nV/√Hz",
        "Langevin 仿真白电压噪声幅度的统计标准误，基于近似独立的噪声块。",
        "SE(√S_V)≈√S_V/√(2(m−1))，m 为噪声块数。",
        LAN,
    ),
}
OUTPUT.update(
    {
        "BmaxT": p(
            "理论最大可测场",
            "B_max,th",
            "µT",
            "保持系统灵敏度、增益恰好达到三倍电压门槛时的最大单侧场幅值。单独最大化该值会偏向噪声较大的设计，请联用下限约束。",
            "B_max,th = Φ_max,th / Aeff。按显示单位为 0.001 Φ_max,th (B/Φ)。",
            FLL_RULE,
        ),
        "BmaxA": p(
            "实际最大可测场",
            "B_max,act",
            "µT",
            "按实际 R_f、M_f 和输出限幅计算的单侧场上限。低增益可增加上限，但可能损失小信号分辨力。仅表示低频锁定状态的输出限制。",
            "B_max,act = U_max |M_f| / (R_f Aeff)（SI）。± 对称时全跨度为该值两倍。",
            FLL_REF,
        ),
        "BminT": p(
            "理论最小可测场",
            "B_min,th",
            "fT/√Hz",
            "在三倍采集卡噪声判据下保留的系统磁场灵敏度。下限均为谱密度，不能直接当作任意带宽内的磁场幅值。",
            "B_min,th = √S_B,sys = √S_Φ,sys / Aeff",
            FLL_RULE,
        ),
        "BminA": p(
            "实际最小可测场",
            "B_min,act",
            "fT/√Hz",
            "取系统噪声和三倍采集门槛中的较大者，作为实际可分辨下限。此项为门槛判据，不是两种随机噪声的均方根合成。",
            "B_min,act = max(B_min,th, B_ADC) ≥ B_min,th = √S_B,sys",
            FLL_RULE,
        ),
        "Badc": p(
            "采集门槛折算场",
            "B_ADC",
            "fT/√Hz",
            "仅由采集卡三倍电压噪声折算的场，不含系统噪声下限。",
            "B_ADC = 3 e_ADC |M_f| / (R_f Aeff)（SI）。按显示单位为 3 e_ADC (B/Φ) / G_act。",
            FLL_RULE,
        ),
        "Gt": p(
            "理论闭环增益",
            "G_th",
            "mV/Φ₀",
            "使输出端系统白噪声等于三倍采集卡电压噪声的闭环线性转换系数。",
            "G_th[mV/Φ₀] = 3 e_ADC[nV/√Hz] / √S_Φ,sys[µΦ₀/√Hz]",
            FLL_RULE,
        ),
        "Ga": p(
            "实际闭环增益",
            "G_act",
            "mV/Φ₀",
            "高环路增益、低频锁定且忽略反馈线圈阻抗时，输出电压对外加磁通的斜率幅值。区别于 SQUID 开环斜率。",
            "G_act = R_f Φ₀ / |M_f|（V/Φ₀），按显示单位为 0.001 R_f[Ω] ΔI_f[µA/Φ₀]。",
            FLL_REF,
        ),
        "Phit": p(
            "理论最大磁通",
            "Φ_max,th",
            "Φ₀",
            "理论增益下从零点到单侧满量程的磁通。",
            "Φ_max,th[Φ₀] = 1000 U_max[V] / G_th[mV/Φ₀]",
            FLL_RULE,
        ),
        "Phia": p(
            "实际最大磁通",
            "Φ_max,act",
            "Φ₀",
            "由反馈电流限幅确定的单侧磁通。",
            "Φ_max,act[Φ₀] = 1000 U_max[V] / G_act[mV/Φ₀]",
            FLL_REF,
        ),
        "Rmatch": p(
            "匹配反馈电阻",
            "R_f,req",
            "Ω",
            "给定互感和系统噪声下，恰好达到三倍采集门槛的电阻。",
            "R_f,req[Ω] = 1000 G_th[mV/Φ₀] / ΔI_f[µA/Φ₀]",
            FLL_RULE,
        ),
        "match": p(
            "闭环增益比",
            "η_FLL",
            "1",
            "≥1 时达到三倍门槛。要在保留系统灵敏度时最大化实际量程，建议约束此项 ≥1，同时限制系统白噪声。",
            "η_FLL = G_act / G_th = R_f / R_f,req = B_max,th / B_max,act",
            FLL_RULE,
        ),
        "span": p(
            "单侧量程下限比",
            "ρ_FLL",
            "√Hz",
            "单侧满量程除以实际最小可测场谱密度。小于 1 √Hz 时，1 Hz 带宽内的门槛已超过满量程。",
            "ρ_FLL = 10⁹ B_max,act[µT] / B_min,act[fT/√Hz]",
            FLL_RULE,
        ),
    }
)
DESIGN.update(
    {
        "dp": p("Pickup 内边长", "dₚ", "µm", "片上单匝正方形拾取环的内孔边长。", "dₚ = Dₚ − 2wₚ", POLYGON),
        "Dp": p("Pickup 外边长", "Dₚ", "µm", "拾取环金属外轮廓边长。", "Dₚ = dₚ + 2wₚ", POLYGON),
        "wpick": p("Pickup 线宽", "wₚ", "µm", "单侧金属宽度，须为正。", "wₚ = (Dₚ − dₚ)/2", POLYGON),
        "Ladd": p(
            "Pickup 附加电感", "Ladd", "pH", "拾取支路额外走线、动能等非负增量。提供支路总电感时仅作估算。", "Lp,est = Lp0 + Ladd", DC
        ),
    }
)
OUTPUT.update(
    {
        "Lw": p("垫圈并联支路电感", "Lw", "pH", "狭缝外端两节点间，排除结侧公共引线。", "Lh + Lsl + Lk 或支路提取值", DC),
        "Aw": p("垫圈局部磁有效面积", "Aw", "mm²", "孤立垫圈近似或同一端口定义的提取值。", "A₀ + Asl 或外部 Aw", SLIT_REF),
        "Lp0": p(
            "Pickup 几何电感",
            "Lp0",
            "pH",
            "忽略开口和连接线的理想方环。",
            "cL(x)·4μ₀dₚ[ln(x+2.8)+0.875]/(2.07π)，x=dₚ/wₚ",
            PICKUP,
        ),
        "Ap0": p(
            "Pickup 几何有效面积",
            "Ap0",
            "mm²",
            "含方环聚焦，不含引线。",
            "cA(x)·dₚDₚ[1−0.68/(x+2.07)^1.75]，x=dₚ/wₚ",
            PICKUP,
        ),
        "Lp": p("Pickup 支路电感", "Lp", "pH", "独立拾取支路，不重复计入垫圈。", "Lp0 + Ladd 或外部 Lp", DC),
        "Ap": p("Pickup 局部有效面积", "Ap", "mm²", "拾取支路响应幅值，方向由模型设置。", "Ap0 或外部 Ap", PICKUP),
        "Lpar": p("并联等效电感", "L∥", "pH", "不含节点外串联寄生。M 为两支路同端参考的互感。", "(Lw Lp − M²)/(Lw + Lp − 2M)", DC),
        "etaW": p("垫圈响应权重", "ηw", "1", "带符号的垫圈支路权重。", "(Lp−M)/(Lw+Lp−2M)", DC),
        "etaP": p("拾取响应权重", "ηp", "1", "两支路权重之和为 1。", "(Lw−M)/(Lw+Lp−2M)", DC),
        "AwPart": p("垫圈响应贡献", "ηw Aw", "mm²", "带方向，未使用系统覆盖值。", "ηw Aw", DC),
        "ApPart": p("Pickup 响应贡献", "±ηp Ap", "mm²", "带方向，未使用系统覆盖值。", "±ηp Ap", DC),
        "Asigned": p("系统有向面积估计", "A±", "mm²", "未取绝对值，反向时先相减。", "ηw Aw ± ηp Ap", DC),
        "LflEff": p(
            "并联后反馈端自感",
            "LFL,eff",
            "nH",
            "保持结端口净电流不变，消去闭合回路屏蔽电流。各项先统一为同一电感单位。",
            "LFL − (Mfw−Mfp)²/(Lw+Lp−2Mwp)",
            DC,
        ),
        "kflEff": p(
            "并联后几何耦合系数", "kFL,eff", "1", "与几何端口电感同组，含结侧串联寄生，不混用外部系统 L。", "Mgeo/√(Lgeo·LFL,eff)，按同一单位", DC
        ),
        "Mfw": p("局部反馈互感", "Mfw", "pH", "紧耦合上覆绕组近似。", "Nf (Lh + Lsl/2)", LINE),
    }
)
COIL_KEYS = ("Nf", "wf", "sf", "gap", "reserve", "h", "er", "fringe")
COIL_VALUES = ("Mfw", "Mgeo", "outer", "margin", "length", "Lfl", "kfl", "LflEff", "kflEff", "Z0", "fs")
from scipy.constants import epsilon_0

BASE = dict(
    T=4.2,
    d=67,
    D=366,
    a=12,
    Lj=0,
    dp=2000,
    Dp=3000,
    Ladd=0,
    Nf=5,
    wf=4,
    sf=4,
    gap=0,
    reserve=0,
    h=360,
    er=3.9,
    fringe=1.3,
    jl=4,
    jw=4,
    Jc=100,
    cs=40,
    R=4,
    Rd=inf,
    en=0.33,
    **{"in": 6.45},
    **FLL_DEFAULTS,
)
ENVELOPES = dict(
    T=(3.8, 4.5),
    d=(5, 500),
    D=(30, 3000),
    a=(0.25, 20),
    Lj=(0, 100),
    dp=(10, 20000),
    Dp=(20, 25000),
    Ladd=(0, 2000),
    Nf=(1, 25),
    wf=(0.5, 20),
    sf=(0.5, 20),
    gap=(0, 30),
    reserve=(0, 30),
    h=(50, 2000),
    er=(1, 15),
    fringe=(1, 1.6),
    jl=(0.2, 5),
    jw=(0.2, 5),
    Jc=(50, 10000),
    cs=(5, 150),
    R=(0.5, 100),
    Rd=(0.5, 300),
    en=(0, 5),
    **{"in": (0, 100)},
    Vadc=(0.01, 1e6),
    Vmax=(0.01, 20),
    Rf=(1, 1e6),
)
NONNEG = {"Ladd", "C", "bc", "cs", "Lj", "en", "in", "gap", "reserve"}
GEOM_KEYS = (
    "dp",
    "Dp",
    "Ladd",
    "d",
    "D",
    "a",
    "Lj",
    "Nf",
    "wf",
    "sf",
    "gap",
    "reserve",
    "h",
    "er",
    "fringe",
)
GEOM_OUTPUTS = (
    "Lp",
    "Lp0",
    "Ap",
    "Ap0",
    "Lw",
    "Aw",
    "Lpar",
    "etaP",
    "etaW",
    "AwPart",
    "ApPart",
    "Asigned",
    "Mfw",
    "A",
    "A0",
    "Asl",
    "Lh",
    "Lsl",
    "Lk",
    "Lgeo",
    "Mgeo",
    "outer",
    "margin",
    "length",
    "Lfl",
    "kfl",
    "LflEff",
    "kflEff",
    "Z0",
    "fs",
)


@dataclass(frozen=True)
class Config:
    shape: str = "square"
    reverse: bool = False
    mutual_ph: float = 0.0
    mfp_ph: float = 0.0
    lw_ph: float | None = None
    lp_ph: float | None = None
    aw_mm2: float | None = None
    ap_mm2: float | None = None
    source: str = ""
    square: bool = True
    override_L: bool = False
    override_Mf: bool = False
    area_mm2: float | None = None
    rdyn_ohm: float | None = None
    ground_slit_ph: float | None = None
    london_nm: float | None = None
    coil_nm: float | None = None
    thickness_nm: float | None = None
    coil_thickness_nm: float | None = None
    kinetic_ph: float | None = None
    squares: float | None = None
    grounded: bool = False
    full_plane: bool = False

    def __post_init__(self):
        if self.shape != "square":
            raise ValueError("仅支持正方形垫圈及片上单匝正方形 Pickup。")
        if not all(isfinite(v) for v in (self.mutual_ph, self.mfp_ph)):
            raise ValueError("支路互感和反馈对 Pickup 的互感须为有限数。")
        for key in (
            "lw_ph",
            "lp_ph",
            "aw_mm2",
            "ap_mm2",
            "area_mm2",
            "ground_slit_ph",
            "london_nm",
            "coil_nm",
            "thickness_nm",
            "coil_thickness_nm",
            "kinetic_ph",
            "squares",
            "rdyn_ohm",
        ):
            x = getattr(self, key)
            if x is not None and (not isfinite(x) or x < 0 or (x == 0 and key != "rdyn_ohm")):
                raise ValueError(f"{key} 需要正有限数（实测动态电阻可为零）。")
        if self.full_plane and not (self.override_L and self.override_Mf and self.area_mm2):
            raise ValueError("整片地平面须使用该版图的 L、Aeff、Mf 提取值。请勾选两项覆盖并填写面积。")
        if self.london_nm is None and any(
            v is not None for v in (self.coil_nm, self.thickness_nm, self.coil_thickness_nm)
        ):
            raise ValueError("有限膜厚修正须同时启用 London 穿透深度。")
        if self.coil_thickness_nm and not self.thickness_nm:
            raise ValueError("启用膜厚时请填写垫圈膜厚。")
        if self.squares is not None:
            if self.kinetic_ph or not self.thickness_nm or self.thickness_nm >= self.london_nm:
                raise ValueError("薄膜动能模型要求 t < λ、提供有效方块数且不同时填提取 Lk。")

    @property
    def kinetic(self):
        if self.squares:
            return MU0 * 1e3 * self.london_nm**2 / self.thickness_nm * self.squares
        return self.kinetic_ph or 0.0


def independent_inputs(cfg):
    keys = list(BASE)
    if cfg.square:
        keys.remove("jl")
    if cfg.override_L:
        keys.append("L")
    if cfg.override_Mf:
        keys = [k for k in keys if k not in COIL_KEYS]
        keys.append("Mf")
    return keys


PERIMETER = {"square": 4.0}


def hole(d, D, cfg):
    return polygon_hole(d, 2 * d / (D - d), cfg.shape)


def polygon_hole(d, x, shape):
    q = PERIMETER[shape]
    return MU0 * 1e6 * q * d / pi * (log(x + 2.8) + 0.2 + 2.7 / q) / 2.07


def focusing_factor(d, D):
    """Drung (2016), Eq. (9), evaluated as w/(d+2.07w) even at w=0."""
    width = (D - d) / 2
    return 1 - 0.68 * (width / (d + 2.07 * width)) ** 1.75


def ring_area(d, D, cfg):
    return 1e-6 * (PERIMETER[cfg.shape] / 4) * d * D * focusing_factor(d, D)


class PortError(ValueError):
    def __init__(self, key, reason):
        self.key = key
        super().__init__(reason)


def parallel(lw, lp, mutual=0.0):
    """Two branch currents run from the same terminal to the other."""
    if not (lw > 0 and lp > 0):
        raise ValueError("两支路自感必须为正。")
    total = (lw - mutual) + (lp - mutual)
    det = lw * lp - mutual**2
    if mutual and abs(det) < 1e-6 * lw * lp:
        # Recover lost bits when two nearly equal products are subtracted.
        from decimal import Decimal, localcontext

        with localcontext() as ctx:
            ctx.prec = 48
            det = float(Decimal(lw) * Decimal(lp) - Decimal(mutual) ** 2)
    if not (isfinite(total) and isfinite(det) and total > 0 and det > 1e-13 * lw * lp):
        raise PortError("Lpar", "电感矩阵非正定或近奇异，要求 Lw·Lp > Mwp² 且留有数值余量。")
    return det / total, (lp - mutual) / total, (lw - mutual) / total


def geometry(d, cfg, require=True):
    if cfg.override_Mf:
        d = dict.fromkeys(COIL_KEYS) | d
    if not set(GEOM_KEYS) <= d.keys():
        return {}
    try:
        return _geometry(d, cfg)
    except (ValueError, ArithmeticError):
        if require:
            raise
        return {}


def _geometry(d, cfg):
    dp, Dp, add, inner, outer, slit, lj, n, w, s, g, res, h, er, fr = (d[k] for k in GEOM_KEYS)
    width = (outer - inner) / 2
    if not Dp > dp > 0:
        raise ValueError("Pickup 必须满足 Dₚ > dₚ > 0，单侧线宽须为正。")
    if width <= 0 or not 0 < slit < inner:
        raise ValueError("需满足 D > d 且 0 < a < d。")
    lh = hole(inner, outer, cfg)
    base_area = ring_area(inner, outer, cfg)
    if cfg.ground_slit_ph is not None:
        ls, extra = cfg.ground_slit_ph, 0.0
    else:
        ls, extra = slot.finite(cfg.shape, inner, width, slit)
    L = lh + ls + cfg.kinetic
    lp0, ap0 = square_pickup.inductance(dp, 2 * dp / (Dp - dp)), square_pickup.area(dp, Dp)
    lw, pickup = cfg.lw_ph or L, cfg.lp_ph or (lp0 + add)
    aw, ap = cfg.aw_mm2 or (base_area + extra), cfg.ap_mm2 or ap0
    reduced, ew, ep = parallel(lw, pickup, cfg.mutual_ph)
    part_w, part_p = ew * aw, (-ep if cfg.reverse else ep) * ap
    signed = part_w + part_p
    if cfg.area_mm2 is None and abs(signed) <= 1e-12 * (abs(part_w) + abs(part_p)):
        raise PortError("A", "两支路场响应抵消或近零，无法可靠折算磁场。请复核方向或输入标定面积。")
    result = dict(
        A=cfg.area_mm2 or abs(signed),
        A0=base_area,
        Asl=extra,
        Lh=lh,
        Lsl=ls,
        Lk=cfg.kinetic,
        Lgeo=lj + reduced,
        Lp0=lp0,
        Ap0=ap0,
        Lw=lw,
        Lp=pickup,
        Aw=aw,
        Ap=ap,
        Lpar=reduced,
        etaW=ew,
        etaP=ep,
        AwPart=part_w,
        ApPart=part_p,
        Asigned=signed,
    )
    if cfg.override_Mf:
        return result | dict.fromkeys(COIL_VALUES)
    build = g + n * w + (n - 1) * s
    margin = width - build
    if not float(n).is_integer() or n < 1:
        raise ValueError("反馈匝数必须为正整数。")
    if margin < res and not isclose(margin, res, abs_tol=1e-10, rel_tol=1e-13):
        raise ValueError(f"反馈线圈越界或留边不足。单侧余量 {margin:.8g} µm，至少需要 {res:g} µm。")
    if er < 1 or fr < 1:
        raise ValueError("相对介电常数和边缘因子均须 ≥ 1。")
    M = n * (lh + ls / 2)
    mf = abs(ew * M + ep * cfg.mfp_ph)
    if mf <= 1e-12 * (abs(ew * M) + abs(ep * cfg.mfp_ph)):
        raise PortError("Mf", "有效反馈互感抵消或接近零，请核对反馈路径。")
    length = 4 * n * (inner + g + build) * 1e-6

    def screening(lam, t):
        return (lam / tanh(t / lam) if t else lam) if lam else 0.0

    he = (
        h
        + screening(cfg.london_nm, cfg.thickness_nm)
        + screening(cfg.coil_nm or cfg.london_nm, cfg.coil_thickness_nm or cfg.thickness_nm)
    ) * 1e-9
    lp = MU0 * he / (w * 1e-6 + 2 * he)
    cp = epsilon_0 * er * fr * w * 1e3 / h
    lf = n * n * (lh + ls / 3) + length * lp * 1e12
    # At fixed total SQUID current the closed loop carries the difference
    # mode. Eliminate it ONCE for both self-inductances and the mutual.
    den = (lw - cfg.mutual_ph) + (pickup - cfg.mutual_ph)
    lf_eff = lf - (M - cfg.mfp_ph) ** 2 / den
    if not (lf_eff - mf**2 / reduced > 1e-13 * lf):
        raise PortError("Mf", "支路与标准反馈绕组的电感矩阵非正定或近奇异。请核对同端口 Lw、Lp、Mwp、Mfp，或手动填写已提取的系统 |Mf|。")
    return result | dict(
        Mfw=M,
        Mgeo=mf,
        outer=inner + 2 * build,
        margin=max(res, margin),
        length=length * 1e3,
        Lfl=lf * 0.001,
        LflEff=lf_eff * 0.001,
        kflEff=mf / sqrt((lj + reduced) * lf_eff),
        kfl=M / sqrt(L * lf),
        Z0=sqrt(lp / cp),
        fs=1e-9 / ((4 if cfg.grounded else 2) * length * sqrt(lp * cp)),
    )


K_I = 2 * pi * KB / PHI0 * 1e6
K_L = 2e-18 / PHI0
K_C = 2 * pi * 1e-21 / PHI0


def multiply_identity(d, result, terms, coefficient):
    """Solve one unknown in result = coefficient × product(x**exponent)."""
    missing = [k for k in (result, *terms) if k not in d]
    if len(missing) != 1:
        return
    key = missing[0]
    try:
        product = coefficient
        for name, power in terms.items():
            if name != key:
                product *= d[name] ** power
        value = product if key == result else (d[result] / product) ** (1 / terms[key])
        if isfinite(value):
            d[key] = value
    except (ZeroDivisionError, TypeError, OverflowError, ValueError):
        # For instance C=0 and beta_c=0 leave R indeterminate.
        return


def sum_identity(d, result, components):
    keys = (result, *components)
    missing = [k for k in keys if k not in d]
    if len(missing) != 1:
        return
    key = missing[0]
    if key == result:
        d[key] = sum(d[k] * w for k, w in components.items())
    else:
        other = sum(d[k] * w for k, w in components.items() if k != key)
        d[key] = (d[result] - other) / components[key]


def positive_key(key, value):
    if key == "Rd" and value == inf:
        return True
    if not isfinite(value):
        return False
    return value >= 0 if key in NONNEG else value > 0


def resolve(inputs, cfg, *, partial=False):
    """Resolve supplied or blank fields, then check redundant inputs and domain."""
    if unknown := set(inputs) - DESIGN.keys():
        raise ValueError(f"未定义的输入 {sorted(unknown)}")
    d = {k: float(v) for k, v in inputs.items() if v is not None}
    sums = {"D": {"d": 1, "wp": 2}, "Dp": {"dp": 1, "wpick": 2}}
    d.setdefault("Ladd", 0.0)
    if cfg.override_Mf:
        for key in COIL_KEYS:
            d[key] = float(BASE[key])  # inactive placeholders, never used for a manual device
    identities = [
        ("I0", {"Jc": 1, "jw": 1, "jl": 1}, 0.01),
        ("C", {"cs": 1, "jw": 1, "jl": 1}, 1),
        ("gamma", {"T": 1, "I0": -1}, K_I),
        ("bl", {"L": 1, "I0": 1}, K_L),
        ("bc", {"I0": 1, "R": 2, "C": 1}, K_C),
    ]
    if cfg.square:
        sums["jl"] = {"jw": 1}
    for key, default in FLL_DEFAULTS.items():
        d.setdefault(key, default)
    d.setdefault("Lj", 0.0)
    d.setdefault("Rd", inf)
    while True:
        previous = set(d)
        for name, components in sums.items():
            sum_identity(d, name, components)
        if all(positive_key(k, v) for k, v in d.items()):
            g = geometry(d, cfg, require=False)
            if g and not cfg.override_L:
                d.setdefault("L", g["Lgeo"])
            if g and not cfg.override_Mf:
                d.setdefault("Mf", g["Mgeo"])
        for name, terms, factor in identities:
            if name in ("I0", "C") and cfg.square and "jw" not in d and "jl" not in d:
                driver = "Jc" if name == "I0" else "cs"
                if name in d and d.get(driver, 0) > 0 and d[name] >= 0:
                    d["jw"] = d["jl"] = sqrt(d[name] / (factor * d[driver]))
            else:
                multiply_identity(d, name, terms, factor)
        if set(d) == previous:
            break

    errors = []
    for key, value in d.items():
        if not positive_key(key, value):
            errors.append(f"{DESIGN[key].symbol} 数值超出允许范围。")
    if "Nf" in d and not d["Nf"].is_integer():
        errors.append("反馈匝数须为正整数。")
    expected = {}
    for name, components in sums.items():
        if set(components).issubset(d):
            expected[name] = sum(d[k] * w for k, w in components.items())
    for name, terms, factor in identities:
        if set(terms).issubset(d) and not any(d[k] == 0 and w < 0 for k, w in terms.items()):
            value = factor
            for k, power in terms.items():
                value *= d[k] ** power
            expected[name] = value
    g = {}
    if not errors:
        try:
            g = geometry(d, cfg)
        except ValueError as exc:
            errors.append(str(exc))
    if g and not cfg.override_L:
        expected["L"] = g["Lgeo"]
    if g and not cfg.override_Mf:
        expected["Mf"] = g["Mgeo"]
    if g and cfg.override_L and not cfg.override_Mf and "L" in d:
        if g["Mgeo"] ** 2 >= d["L"] * g["LflEff"] * 1000:
            errors.append("外部 L 与几何反馈估计不相容，要求 Mf² < L·LFL,eff。请核对系统提取值。")
    for key, value in expected.items():
        if key in d and not isclose(d[key], value, rel_tol=1e-9, abs_tol=1e-8):
            symbol = DESIGN[key].symbol
            errors.append(f"{symbol} 矛盾：输入 {d[key]:.8g}，关联式给出 {value:.8g}。")
    missing = [spec.symbol for key, spec in DESIGN.items() if key not in d]
    if cfg.area_mm2 is not None and not (isfinite(cfg.area_mm2) and cfg.area_mm2 > 0):
        errors.append("面积覆盖值必须是正有限数。")
    if cfg.rdyn_ohm is not None and not (isfinite(cfg.rdyn_ohm) and cfg.rdyn_ohm >= 0):
        errors.append("动态电阻实测值必须是非负有限数。")
    # Consistent redundant observations constrain the point. Always evaluate
    # with canonical forward values so JSON replay cannot depend on UI hints.
    if not errors and g:
        if not cfg.override_L:
            d["L"] = g["Lgeo"]
        if not cfg.override_Mf:
            d["Mf"] = g["Mgeo"]
        d["wp"] = (d["D"] - d["d"]) / 2
        d["wpick"] = (d["Dp"] - d["dp"]) / 2
        if cfg.square and "jw" in d:
            d["jl"] = d["jw"]
        for name, terms, factor in identities:
            if set(terms) <= d.keys():
                v = factor
                for k, power in terms.items():
                    v *= d[k] ** power
                d[name] = v
    if cfg.override_Mf:
        d.update(dict.fromkeys(COIL_KEYS))
    if partial:
        return d, g, errors, missing
    if errors:
        raise ValueError("\n".join(errors))
    if missing:
        raise ValueError("缺少可推导的输入：" + "、".join(missing))
    return d, g
