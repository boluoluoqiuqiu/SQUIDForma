"""Parameter definitions and reversible identities. Display units at the API boundary."""
from dataclasses import dataclass
from math import hypot, inf, isclose, isfinite, log, pi, sqrt, tan

from .fll import FLL_DEFAULTS, FLL_KEYS
from scipy.constants import Boltzmann as KB, h as H, e as E, mu_0 as MU0

PHI0 = H / (2 * E)
HB = "Clarke & Braginski (eds.), The SQUID Handbook, Vol. I (2004)"
DR = "Drung, Knappe & Koch, Theory for the multiloop dc superconducting quantum interference device magnetometer and experimental verification (1995)"
SC = "Schmelz, Development of a high sensitive receiver system for transient electromagnetics (2014)"
RCSJ = f"{HB}, pp. 44–46, Eqs. (2.35)–(2.39)"
LAN = f"{HB}, pp. 53–56, §2.2.3.2"
READ = f"{HB}, pp. 137–138, Eqs. (4.12)–(4.13); {SC}, p. 16, Eq. (2.15), pp. 42–43, §5.3"
GEO = f"{DR}, pp. 4089–4091, §§II–III, Fig. 1"
BAND = f"{HB}, pp. 53–59, §2.2.3.2"
DAMPING = f"{DR}, p. 4092, §IV, Eqs. (13)–(17)"
FLL_REF = f"{HB}, pp. 129–130, §4.2.1; {SC}, p. 61, §6.2"
FLL_RULE = FLL_REF + "。三倍门槛为本项目设计要求。两侧使用相同频段的单边白噪声幅度谱密度。"
HANDBOOK_DOMAIN = {"bl":(.5,5.2),"gb":(0.,1.25),"gamma":(0.,1.),"bc":(0.,1.)}
DRUNG_DOMAIN = {"gb":(0.,.8),"bc":(0.,1.)}
LANGEVIN_DOMAIN = {"bl":(.012,25.),"gamma":(0.,1.),"bc":(0.,2.)}
MAX_DAMPING_RATIO = 30.


def effective_beta(beta, damping_ratio, normalized_voltage):
    """Magnitude of jωL || Rd, expressed as the equivalent screening parameter."""
    if damping_ratio == 0 or beta == 0:
        return beta
    return beta / hypot(1., pi*beta*damping_ratio*abs(normalized_voltage))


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


# Drung Fig. 1 measures ws across one strip and Ds across both strips and their gap.
SPOKE_LINE_COUNT = 2
DESIGN = {
    "T": p("温度", "T", "K", "结分流电阻的噪声温度，阻尼电阻采用同一温度。", "", f"{HB}, pp. 51–53, Eqs. (2.43)–(2.45)"),
    "N": p("并联回路数", "N", "个", "均匀分布的并联扇区数量。", "", GEO),
    "Dp": p("Pickup 外尺寸", "Dₚ", "mm", "圆形直径或正多边形对边距。", "", GEO),
    "wp": p("Pickup 线宽", "wₚ", "µm", "环的径向金属线宽。", "", GEO),
    "dp": p("Pickup 内尺寸", "dₚ", "mm", "内圈直径或对边距。", "dₚ = Dₚ − 2wₚ", GEO),
    "ws": p("Spoke 单侧线宽", "wₛ", "µm", "对称共面辐条中一条金属线的宽度。两条等宽金属线合计 2wₛ。", "", f"{GEO}, Eq. (11)"),
    "ds": p("Spoke 缝宽", "dₛ", "µm", "两金属边缘之间的缝宽。", "", GEO),
    "Ds": p("Spoke 含缝总宽", "Dₛ", "µm", "两条等宽金属线及中间缝隙，从一侧外缘量到另一侧外缘。", "Dₛ = 2wₛ + dₛ", GEO),
    "lam": p("London 穿透深度修正", "λL", "nm", "为 0 时关闭修正。大于 0 时在 Eq. (4)/(11) 中用 dₛ+2λL，金属外缘位置保持原值。", "", f"{DR}, p. 4090, §III, Eq. (11)"),
    "Lj": p("结连线寄生电感", "Lⱼ", "pH", "版图提取值。手工输入 0 表示理想无寄生，留空可用论文粗估。", "缺省粗估 Lⱼ/pH = 8 + N", f"{DR}, p. 4091, §III, Fig. 3"),
    "wf": p("反馈线宽", "w_f", "µm", "与 pickup 同平面的单匝反馈线宽，几何按 Drung Fig. 1。", "", GEO),
    "df": p("反馈缝宽", "d_f", "µm", "反馈线和相邻 pickup 金属边缘的间距。", "", GEO),
    "Df": p("反馈组合宽度", "D_f", "µm", "pickup 线宽、反馈缝宽和反馈线宽之和。", "D_f = wₚ + d_f + w_f", f"{DR}, p. 4090, Eq. (5)"),
    "Mf": p("反馈互感", "M_f", "pH", "反馈单匝电流至 SQUID 的互感幅值，可用实测或提取值覆盖几何模型。", "M_f = μ₀c_f/(2π) · [ln(8c_f/[π(w_f+2d_f,eff)])−2] · Aeff/Aₚ", f"{DR}, p. 4090, Eqs. (5)–(7)"),
    "L": p("SQUID 总电感", "L", "pH", "Handbook 的 SQUID 电感 L（请求中的 Ls）。可填版图提取或测量值，覆盖 Eq. (8)。", "L = Lₚ/N² + Lsp/N + Lⱼ", f"{HB}, p. 45, Eq. (2.36); {DR}, pp. 4090–4091, Eqs. (8)–(12)"),
    "jl": p("单结长度", "ℓJJ", "µm", "矩形有源结长度，默认锁定正方形。", "", f"{SC}, p. 37, §5.2"),
    "jw": p("单结宽度", "wJJ", "µm", "矩形有源结宽度。", "", f"{SC}, p. 37, §5.2"),
    "Jc": p("临界电流密度", "Jc", "A/cm²", "单结的临界电流密度。", "I₀ = Jc · ℓJJ · wJJ，先统一单位", f"{SC}, pp. 37, 54, §§5.2, 5.7"),
    "I0": p("单结临界电流", "I₀", "µA", "两个对称结各自的临界电流，零外加磁通的理想 SQUID 总临界电流为 2I₀。", "I₀[µA] = 0.01 Jc[A/cm²] · ℓJJ[µm] · wJJ[µm]", f"{HB}, pp. 45–46, Eq. (2.40); {SC}, pp. 14, 37, Eq. (2.8), §5.2"),
    "cs": p("结单位面积电容", "cJJ", "fF/µm²", "工艺输入。有效总电容可由工艺面积模型或直接给定。", "C = cJJ · ℓJJ · wJJ", f"{SC}, pp. 30–33, §4.3; p. 37, §5.2"),
    "C": p("单结电容", "C", "fF", "每个结的有效电容。", "C = cJJ · ℓJJ · wJJ", RCSJ),
    "R": p("单结分流电阻", "R", "Ω", "RCSJ 中的每结有效分流电阻。两个结的高偏置并联电阻为 R/2。", "", RCSJ),
    "Rd": p("SQUID 电感并联阻尼", "R_damping", "Ω", "跨 SQUID 电感的物理电阻。仿真中留空或填写 inf 均为阻尼开路。有限值用于经验阻尼计算或 Langevin 环流方程。", "", f"{HB}, p. 59, §2.2.3.2; {DR}, p. 4092, §IV"),
    "gamma": p("热噪声参数", "Γ", "1", "结的热能相对 Josephson 耦合能。", "Γ = 2πkBT/(I₀Φ₀)", f"{HB}, pp. 51–52, §2.2.3.1"),
    "bl": p("屏蔽参数", "βL", "1", "对称 SQUID 归一化电感。", "βL = 2LI₀/Φ₀", f"{HB}, p. 46, §2.2.2, Eq. (2.39)"),
    "bc": p("McCumber 参数", "βc", "1", "单结的惯性／阻尼参数。0 对应过阻尼 RSJ 极限。", "βc = 2πI₀R²C/Φ₀", f"{HB}, p. 46, §2.2.2, Eqs. (2.37)–(2.38)"),
    "en": p("读出等效电压噪声", "e_in", "nV/√Hz", "输入折算到 SQUID 端的单边白噪声幅度谱密度。", "", READ),
    "in": p("读出等效电流噪声", "i_in", "pA/√Hz", "从 SQUID 偏置端注入的输入等效白噪声幅度谱密度。", "", READ),
}
DESIGN.update({
    "Vadc": p("采集卡最小电压", "e_ADC", "nV/√Hz", "采集卡最小可采集电压的单边幅度谱密度，折算到 FLL 输出端，填写乘三之前的正值。用户自行换算带宽，程序不再积分。示例 1 nV/√Hz。", "", FLL_RULE),
    "Vmax": p("单侧最大输出", "U_max", "V", "距工作零点的线性输出余量。±1.25 V 填 1.25。若采集卡先削顶，填折算到同一节点的较小限值。", "", FLL_REF),
    "Rf": p("FLL 反馈电阻", "R_f", "Ω", "输出电压转换为反馈线圈电流的有效电阻，独立于结分流电阻和电感并联阻尼。示例 500 Ω。读出噪声输入应包含实际反馈网络噪声。", "", FLL_REF),
})
OUTPUT = {
    "B": p("本征磁场白噪声", "√S_B", "fT/√Hz", "均匀垂直磁场输入折算的 SQUID 本征白噪声幅度谱密度。", "√S_B = √S_Φ/Aeff", f"{HB}, p. 52, §2.2.3.1; {DR}, p. 4093, Eq. (18)"),
    "F": p("本征磁通白噪声", "√S_Φ", "µΦ₀/√Hz", "工作点的单边白磁通噪声。", "开路经验用 S_Φ=s_ΦΦ₀³/(2πI₀R)。有限阻尼经验用 S_Φ=2Lε，ε 来自式 (17)。仿真用 S_Φ=S_V/|V_Φ|²。", f"{BAND}, Eqs. (2.49)–(2.50); {DAMPING}; {LAN}"),
    "Vphi": p("磁通—电压传递系数", "|V_Φ|", "µV/Φ₀", "固定偏置电流处磁通导数的绝对值。", "开路经验用 v_Φ=f(βL)g(ΓβL)。有限阻尼经验用 v_Φ=4α/(1+β_eff)。仿真对工作点附近的平均电压做中心差分。SI 中 V_Φ=v_ΦI₀R/Φ₀。", f"{BAND}, Eqs. (2.47)–(2.48); {DAMPING}; {LAN}"),
    "Rdyn": p("动态电阻", "R_dyn", "Ω", "工作点处固定磁通的电压对偏置电流导数。", "R_dyn=∂V/∂I。经验读出折算可用实测值，默认开路取 R，有限阻尼取 R/√2。仿真用平均电压中心差分。", f"{READ}; {DAMPING}; {LAN}"),
    "A": p("有效面积", "Aeff", "mm²", "均匀垂直磁场的等效面积。", "Aeff = Aₚ/N − A_sp", f"{DR}, p. 4089, Eqs. (1)–(4)"),
    "BF": p("磁场／磁通换算", "B/Φ", "nT/Φ₀", "产生一磁通量子的法向磁场。", "B/Φ（nT/Φ₀）= 10⁹Φ₀/Aeff[m²]", f"{DR}, p. 4089, Eq. (1); {SC}, p. 42, §5.3"),
    "Vs": p("可用电压摆幅", "2δV", "µV", "固定偏置下，工作点至两端极值较小电压差的两倍。Drung 式 (16) 已包含因子 2。", "仿真用 2δV=2 min(V_b−V_min,V_max−V_b)。经验模式用式 (16) 与 (14) 的比值 2δV=|V_Φ|Φ₀(4−α)/(4π)，α=1−√(ΓβL)。", DAMPING),
    "Vpp": p("峰峰电压摆幅", "ΔV", "µV", "固定偏置电流下一周期内的最高电压减最低电压。对称双结也可能有偏离电压中点的工作点。", "ΔV=V_max−V_min。恒有 ΔV≥2δV。经验模式无完整曲线，按电压居中近似 ΔV≈2δV，只有 Langevin 独立求极值。", f"{HB}, p. 48, §2.2.2, Fig. 2.9; {DR}, pp. 4091–4092, §IV"),
    "energy": p("本征能量灵敏度", "ε", "h", "本征能量分辨率，以 Planck 常数为单位显示。", "ε=S_Φ/(2L)。开路经验等价于式 (2.53)。有限阻尼经验取 [4+2R/R_damping+2(R/(L|V_Φ|))²]kBTL/R，R_damping=R 时为式 (17)。", f"{HB}, pp. 52–53, 59, Eq. (2.53); {DAMPING}"),
    "Bs": p("系统磁场白噪声", "√S_B,sys", "fT/√Hz", "包含读出输入等效电压、电流噪声。采集卡在 FLL 量程页单独比较，勿重复计入。", "√S_B,sys = √S_Φ,sys/Aeff", READ),
    "Fs": p("系统磁通白噪声", "√S_Φ,sys", "µΦ₀/√Hz", "假定读出两项与本征噪声相互独立。", "S_Φ,sys = S_Φ + (e_in/|V_Φ|)² + (i_in R_dyn/|V_Φ|)²", READ),
    "Es": p("系统能量灵敏度", "ε_sys", "h", "按 SQUID 总电感折算的系统能量分辨率。", "ε_sys = S_Φ,sys/(2L)", READ),
    "Vn": p("本征电压白噪声", "√S_V", "nV/√Hz", "SQUID 端单边白电压噪声。", "经验用 S_V=S_Φ|V_Φ|²。仿真用连续电压块均值在低频的方差估计 s_V=2τ_block Var(v̄)，S_V=s_V I₀RΦ₀/(2π)。", f"{BAND}; {DAMPING}"),
    "Vn_fit": p("独立电压拟合交叉核对", "√S_V,fit", "nV/√Hz", "仅开路经验公式提供的独立电压噪声拟合，用于交叉核对。", "s_V≈0.62 βL⁻⁰·³(80ΓβL)⁰·²，S_V=s_V I₀RΦ₀/(2π)。", f"{HB}, pp. 57–58, Fig. 2.16(b)"),
    "beff": p("有效磁屏蔽参数", "β_eff", "1", "由 Josephson 频率下电感 L 和并联阻尼的阻抗幅值定义。开路时等于 βL。", "β_eff=βL/√[1+(2π|V_b|L/(Φ₀R_damping))²]。经验用 V_b≈I₀R/π，仿真用时间平均 V_b。", DAMPING),
    "Mdyn": p("电流—磁通灵敏度", "M_dyn", "pH", "电流扰动等价的磁通扰动幅值。", "|M_dyn| = |R_dyn/V_Φ|", READ),
    "If": p("反馈电流周期", "ΔI_f", "µA/Φ₀", "产生一磁通量子所需反馈电流。", "ΔI_f = Φ₀/|M_f|", f"{DR}, p. 4090, Eq. (7)"),
    "Ap": p("整个 Pickup 有效面积", "Aₚ", "mm²", "整个环的有效面积。", "Aₚ = qDₚdₚ/4，其中正 N 边形 q = N tan(π/N)，圆形 q = π。", GEO),
    "Asp": p("单根 Spoke 寄生面积", "A_sp", "mm²", "在均匀垂直场下抵消 pickup 通量的有效面积。", "A_sp = (Dₚ−wₚ)dₛ,eff/2", GEO),
    "Lpickup": p("整个 Pickup 电感", "Lₚ", "pH", "未分割环的电感。", "Lₚ = μ₀cₚ/(2π)·[ln(8cₚ/(πwₚ))−2]", f"{DR}, p. 4090, Eqs. (9)–(10)"),
    "Lsp": p("单根 Spoke 电感", "L_sp", "pH", "Drung 原文的 Lₛ。", "L_sp = μ₀π/[2 ln(4Dₛ/dₛ)] · [(Dₚ−wₚ)/2 + NDₛ/25]", f"{DR}, pp. 4090–4091, Eqs. (11)–(12)"),
    "Lgeo": p("几何电感估算", "L_geom", "pH", "Drung 模型给出的总电感，独立于用户覆盖值。", "L_geom = Lₚ/N² + L_sp/N + Lⱼ", GEO),
    "Mgeo": p("反馈几何互感估算", "M_f,geom", "pH", "几何模型独立计算的反馈互感。", DESIGN["Mf"].formula, DESIGN["Mf"].source),
    "cp": p("Pickup 中线周长", "cₚ", "mm", "环金属中心线周长。", "cₚ = q(Dₚ−wₚ)，其中正 N 边形 q = N tan(π/N)，圆形 q = π。", f"{DR}, p. 4090, Eq. (10)"),
    "cf": p("反馈中线周长", "c_f", "mm", "反馈线的中心线周长。", "c_f = q(Dₚ+2d_f+w_f)，内侧用 q(dₚ−2d_f−w_f)。正 N 边形 q = N tan(π/N)，圆形 q = π。", f"{DR}, p. 4090, Eq. (6)"),
    "dse": p("Spoke 有效缝宽", "dₛ,eff", "µm", "包含磁通集中的等效缝宽。", "dₛ,eff = [(Dₛ+dₛ)²√(Dₛdₛ)/4]^(1/3)", f"{DR}, p. 4089, Eq. (4)"),
    "dfe": p("反馈有效缝宽", "d_f,eff", "µm", "包含磁通集中的反馈等效缝宽。", "d_f,eff = [(D_f+d_f)²√(D_fd_f)/4]^(1/3)", f"{DR}, p. 4090, Eq. (5)"),
    "gb": p("热屏蔽参数积", "ΓβL", "1", "归一化热涨落与 SQUID 电感。", "ΓβL = L/(πL_F)", f"{HB}, pp. 51–52, 57, §2.2.3"),
    "Lf": p("热涨落阈值电感", "L_F", "nH", "Handbook 热涨落阈值电感。", "L_F = (Φ₀/2π)²/(kBT)", f"{HB}, p. 51, §2.2.3.1"),
    "Ib": p("工作点偏置电流", "I_b", "µA", "Langevin 偏置扫描选出的工作点或用户指定的偏置。", "在所选 Φa/Φ₀ 扫描 |∂V/∂Φa|，或使用输入的 I_b/I₀。", LAN),
    "Vb": p("工作点电压", "V_b", "µV", "工作点端电压的时间平均。", "V_b = I₀R⟨(δ̇₁+δ̇₂)/2⟩", RCSJ),
    "fV": p("读出电压折算磁通噪声", "√S_Φ,e", "µΦ₀/√Hz", "读出等效电压噪声的磁通贡献。", "e_in/|V_Φ|", READ),
    "fI": p("读出电流折算磁通噪声", "√S_Φ,i", "µΦ₀/√Hz", "读出等效电流噪声的磁通贡献。", "i_in |R_dyn/V_Φ|", READ),
    "noise_se": p("白噪声统计标准误", "SE_V", "nV/√Hz", "Langevin 仿真白电压噪声幅度的统计标准误，基于近似独立的噪声块。", "SE(√S_V)≈√S_V/√(2(m−1))，m 为噪声块数。", LAN),
}
OUTPUT.update({
    "BmaxT": p("理论最大可测场", "B_max,th", "µT", "保持系统灵敏度、增益恰好达到三倍电压门槛时的最大单侧场幅值。单独最大化该值会偏向噪声较大的设计，请联用下限约束。", "B_max,th = Φ_max,th / Aeff。按显示单位为 0.001 Φ_max,th (B/Φ)。", FLL_RULE),
    "BmaxA": p("实际最大可测场", "B_max,act", "µT", "按实际 R_f、M_f 和输出限幅计算的单侧场上限。低增益可增加上限，但可能损失小信号分辨力。仅表示低频锁定状态的输出限制。", "B_max,act = U_max |M_f| / (R_f Aeff)（SI）。± 对称时全跨度为该值两倍。", FLL_REF),
    "BminT": p("理论最小可测场", "B_min,th", "fT/√Hz", "在三倍采集卡噪声判据下保留的系统磁场灵敏度。下限均为谱密度，不能直接当作任意带宽内的磁场幅值。", "B_min,th = √S_B,sys = √S_Φ,sys / Aeff", FLL_RULE),
    "BminA": p("实际最小可测场", "B_min,act", "fT/√Hz", "取系统噪声和三倍采集门槛中的较大者，作为实际可分辨下限。此项为门槛判据，不是两种随机噪声的均方根合成。", "B_min,act = max(B_min,th, B_ADC) ≥ B_min,th = √S_B,sys", FLL_RULE),
    "Badc": p("采集门槛折算场", "B_ADC", "fT/√Hz", "仅由采集卡三倍电压噪声折算的场，不含系统噪声下限。", "B_ADC = 3 e_ADC |M_f| / (R_f Aeff)（SI）。按显示单位为 3 e_ADC (B/Φ) / G_act。", FLL_RULE),
    "Gt": p("理论闭环增益", "G_th", "mV/Φ₀", "使输出端系统白噪声等于三倍采集卡电压噪声的闭环线性转换系数。", "G_th[mV/Φ₀] = 3 e_ADC[nV/√Hz] / √S_Φ,sys[µΦ₀/√Hz]", FLL_RULE),
    "Ga": p("实际闭环增益", "G_act", "mV/Φ₀", "高环路增益、低频锁定且忽略反馈线圈阻抗时，输出电压对外加磁通的斜率幅值。区别于 SQUID 开环斜率。", "G_act = R_f Φ₀ / |M_f|（V/Φ₀），按显示单位为 0.001 R_f[Ω] ΔI_f[µA/Φ₀]。", FLL_REF),
    "Phit": p("理论最大磁通", "Φ_max,th", "Φ₀", "理论增益下从零点到单侧满量程的磁通。", "Φ_max,th[Φ₀] = 1000 U_max[V] / G_th[mV/Φ₀]", FLL_RULE),
    "Phia": p("实际最大磁通", "Φ_max,act", "Φ₀", "由反馈电流限幅确定的单侧磁通。", "Φ_max,act[Φ₀] = 1000 U_max[V] / G_act[mV/Φ₀]", FLL_REF),
    "Rmatch": p("匹配反馈电阻", "R_f,req", "Ω", "给定互感和系统噪声下，恰好达到三倍采集门槛的电阻。", "R_f,req[Ω] = 1000 G_th[mV/Φ₀] / ΔI_f[µA/Φ₀]", FLL_RULE),
    "match": p("闭环增益比", "η_FLL", "1", "≥1 时达到三倍门槛。要在保留系统灵敏度时最大化实际量程，建议约束此项 ≥1，同时限制系统白噪声。", "η_FLL = G_act / G_th = R_f / R_f,req = B_max,th / B_max,act", FLL_RULE),
    "span": p("单侧量程下限比", "ρ_FLL", "√Hz", "单侧满量程除以实际最小可测场谱密度。小于 1 √Hz 时，1 Hz 带宽内的门槛已超过满量程。", "ρ_FLL = 10⁹ B_max,act[µT] / B_min,act[fT/√Hz]", FLL_RULE),
})
METRICS = tuple(OUTPUT)[:14] + ("Mdyn", "If", "Ib", "Vb") + FLL_KEYS
BASE = dict(T=4.2, N=8, Dp=2, wp=60, ws=20, ds=3, lam=0, wf=10, df=4,
            jl=0.8, jw=0.8, Jc=1562.5, cs=62.5, R=18, Rd=inf, en=0.33, **{"in":6.45}, **FLL_DEFAULTS)

# Search envelopes apply only when a free optimization limit is infinite.
# An explicit finite user limit takes precedence.
ENVELOPES = dict(T=(3.8,4.5), N=(4,32), Dp=(0.5,15), wp=(2,500), ws=(1,250),
                 ds=(0.25,30), lam=(0,200), Lj=(0,200), wf=(1,150), df=(0.25,100),
                 jl=(0.2,5), jw=(0.2,5), Jc=(100,10000), cs=(5,150),
                 R=(0.5,100), Rd=(0.5,300), en=(0,5), **{"in":(0,100)},
                 Vadc=(.01,1e6),Vmax=(.01,20),Rf=(1,1e6))
NONNEG = {"C", "bc", "cs", "Lj", "lam", "en", "in"}

@dataclass(frozen=True)
class Config:
    shape: str = "polygon"  # regular N-sided polygon or circular
    feedback: str = "outer"  # outer, inner
    square: bool = True
    override_L: bool = False
    override_Mf: bool = False
    spoke: str = "coplanar"  # measured alternative requires override_L and external effective area
    area_mm2: float | None = None
    rdyn_ohm: float | None = None

    def __post_init__(self):
        if self.shape not in {"polygon","circular"}:
            raise ValueError("Pickup 外形须为 polygon（边数 = N）或 circular（圆形）。")


def independent_inputs(cfg):
    """Inputs that uniquely specify a design for this geometry configuration."""
    keys = [*BASE,"Lj"]
    if cfg.square:
        keys.remove("jl")
    if cfg.override_L:
        keys.append("L")
    if cfg.override_Mf:
        keys.append("Mf")
    return keys


def pickup_shape_factor(shape,n):
    """Dimensionless factor for the Drung pickup area and centerline perimeters."""
    return pi if shape=="circular" else n*tan(pi/n)


def slit(eff_outer, eff_gap):
    return (((eff_outer + eff_gap)**2 / 4) * sqrt(eff_outer * eff_gap))**(1/3)


def geometry(d, cfg, require=True):
    """Drung Eqs. (1)-(12), SI internally. Shape and N can be independent."""
    needed = {"N", "Dp", "wp", "ws", "ds", "lam", "Lj", "wf", "df"}
    if not needed.issubset(d):
        return {}
    n, diam = d["N"], d["Dp"] * 1e-3
    wp, ws, gap, wf, df = (d[k] * 1e-6 for k in ("wp","ws","ds","wf","df"))
    dj = gap + 2 * d["lam"] * 1e-9
    spoke_total = SPOKE_LINE_COUNT*ws + gap
    inner = diam - 2*wp
    if not (n >= 4 and inner > 0 and dj < spoke_total / 3):
        if not require:
            return {}
        raise ValueError("几何超出共面近似：N≥4，Dₚ>2wₚ，有效缝宽 dₛ+2λL < Dₛ/3。")
    q = pickup_shape_factor(cfg.shape,n)
    cp = q * (diam - wp)
    dse = slit(spoke_total, dj)
    ap = q * diam * inner / 4
    asp = (diam - wp) * dse / 2
    area = ap / n - asp
    lj = d["Lj"] * 1e-12
    lp = MU0 * cp / (2*pi) * (log(8*cp/(pi*wp)) - 2)
    ls = (pi*MU0/2) / log(4*spoke_total/dj) * ((diam-wp)/2 + n*spoke_total/25)
    cf = q * (diam + 2*df + wf if cfg.feedback == "outer" else inner - 2*df - wf)
    dfe = slit(wp+df+wf, df)
    argument = 8*cf / (pi*(wf+2*dfe))
    if min(lp, area) <= 0 or argument <= E2:
        if not require:
            return {}
        raise ValueError("Pickup 或反馈几何无效。请检查内径、线宽、缝宽及有效面积。")
    mg = MU0*cf/(2*pi) * (log(argument)-2) * area/ap
    return dict(A=(cfg.area_mm2 if cfg.area_mm2 is not None else area*1e6),
                Ap=ap*1e6, Asp=asp*1e6, Lpickup=lp*1e12, Lsp=ls*1e12,
                Lgeo=(lp/n**2+ls/n+lj)*1e12, Mgeo=mg*1e12,
                cp=cp*1e3, cf=cf*1e3, dse=dse*1e6, dfe=dfe*1e6)


E2 = 7.38905609893065
K_I = 2*pi*KB/PHI0*1e6
K_L = 2e-18/PHI0
K_C = 2*pi*1e-21/PHI0


def multiply_identity(d, result, terms, coefficient):
    """Solve one unknown in result = coefficient × product(x**exponent)."""
    missing = [k for k in (result,*terms) if k not in d]
    if len(missing) != 1:
        return
    key = missing[0]
    try:
        product = coefficient
        for name,power in terms.items():
            if name != key:
                product *= d[name]**power
        value = product if key == result else (d[result]/product)**(1/terms[key])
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
    d = {k: float(v) for k, v in inputs.items() if v is not None}
    sums = {"dp":{"Dp":1, "wp":-0.002}, "Ds":{"ws":SPOKE_LINE_COUNT, "ds":1},
            "Df":{"wp":1, "wf":1, "df":1}}
    identities = [
        ("I0", {"Jc":1,"jw":1,"jl":1}, .01),
        ("C", {"cs":1,"jw":1,"jl":1}, 1),
        ("gamma", {"T":1,"I0":-1}, K_I),
        ("bl", {"L":1,"I0":1}, K_L),
        ("bc", {"I0":1,"R":2,"C":1}, K_C),
    ]
    if cfg.square:
        sums["jl"] = {"jw":1}
    for key,default in FLL_DEFAULTS.items():
        d.setdefault(key,default)
    d.setdefault("lam", 0.)
    d.setdefault("Rd", inf)
    while True:
        previous = set(d)
        for name, components in sums.items():
            sum_identity(d, name, components)
        if "Lj" not in d and "N" in d:
            d["Lj"] = 8 + d["N"]
        if all(positive_key(k, v) for k, v in d.items()):
            g = geometry(d, cfg, require=False)
            if g and not cfg.override_L:
                d.setdefault("L", g["Lgeo"])
            if g and not cfg.override_Mf:
                d.setdefault("Mf", g["Mgeo"])
        for name, terms, factor in identities:
            if name in ("I0","C") and cfg.square and "jw" not in d and "jl" not in d:
                driver = "Jc" if name == "I0" else "cs"
                if name in d and d.get(driver,0)>0 and d[name]>=0:
                    d["jw"] = d["jl"] = sqrt(d[name]/(factor*d[driver]))
            else:
                multiply_identity(d,name,terms,factor)
        if set(d) == previous:
            break

    errors = []
    for key, value in d.items():
        if not positive_key(key, value):
            errors.append(f"{DESIGN[key].symbol} 数值超出允许范围。")
    if "N" in d and (d["N"] < 4 or not float(d["N"]).is_integer()):
        errors.append("N 应为 ≥4 的整数。")
    expected = {}
    for name, components in sums.items():
        if set(components).issubset(d):
            expected[name] = sum(d[k]*w for k,w in components.items())
    for name, terms, factor in identities:
        if set(terms).issubset(d) and not any(d[k] == 0 and w < 0 for k,w in terms.items()):
            value = factor
            for k, power in terms.items():
                value *= d[k]**power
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
    for key, value in expected.items():
        if key in d and not isclose(d[key], value, rel_tol=2e-5, abs_tol=1e-8):
            symbol = DESIGN[key].symbol
            errors.append(f"{symbol} 矛盾：输入 {d[key]:.8g}，关联式给出 {value:.8g}。")
    missing = [spec.symbol for key, spec in DESIGN.items() if key not in d]
    if cfg.area_mm2 is not None and not (isfinite(cfg.area_mm2) and cfg.area_mm2 > 0):
        errors.append("面积覆盖值必须是正有限数。")
    if cfg.rdyn_ohm is not None and not (isfinite(cfg.rdyn_ohm) and cfg.rdyn_ohm >= 0):
        errors.append("动态电阻实测值必须是非负有限数。")
    if cfg.spoke == "stripline" and (not cfg.override_L or cfg.area_mm2 is None or not cfg.override_Mf):
        errors.append("Stripline 需要提供 L、Aeff 和 M_f 的电磁提取或实测值。")
    if partial:
        return d, g, errors, missing
    if errors or missing:
        raise ValueError("\n".join(errors + (["缺少可推导的输入：" + "、".join(missing)] if missing else [])))
    return d, g

