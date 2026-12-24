"""Field definitions shared between the Qt editor and the preset library."""
from math import isnan

METHODS = {"经验公式":"fit","Langevin 仿真":"langevin"}
SHAPES = {"正多边形":"polygon","圆形":"circular"}
SPOKES = {"共面 coplanar":"coplanar","叠层 stripline（提取值）":"stripline"}
FEEDBACK = {"外侧":"outer","内侧":"inner"}
QUALITY = {"预览":"preview","标准":"standard","核验":"verify"}
MODEL_DEFAULTS = dict(shape="正多边形",spoke="共面 coplanar",feedback="外侧",
                      method="经验公式",quality="标准",area="",rdyn="",square=True,
                      override_L=False,override_Mf=False,seed="5489",budget="128",bias="",flux="0.25")
BOTH_METHODS = "经验公式和 Langevin 仿真均生效。"
WORKING_POINT_ONLY = "仅在 Langevin 仿真中生效。"
# Each entry contains the meaning, input unit and applicability for the sidebar.
MODEL_FIELD_HELP = {
    "keep_steps": ("勾选后，独立量采用本行指定步长，不再因关联量步长或目标容差加密。未勾选时自动取较细步长。两种模式均检查约束和目标容差。等式反算量可能不落格。","开关","仅优化"),
    "shape": (
        "正多边形的边数等于并联回路数 N。默认 N = 8 时为正八边形。圆形按圆环计算，N 仍是切分并联的回路数。外形用于计算有效面积、几何电感和反馈互感。",
        "无单位（分类选项）",BOTH_METHODS),
    "spoke": (
        "共面 coplanar 表示两条辐条导线在同一层并排，按共面几何计算。选择叠层 stripline 时，需提供有效面积 Aeff，并勾选「用输入 L」和「用输入 M_f」后填写提取值或实测值。",
        "无单位（分类选项）",BOTH_METHODS),
    "feedback": (
        "单匝反馈线的位置，可布置在 Pickup 环导线外侧或内侧。程序据此计算反馈线周长和几何反馈互感。",
        "无单位（分类选项）",BOTH_METHODS),
    "quality": (
        "控制 Langevin 数值计算的积分时间、采样数等设置。预览用时较短，标准适合一般计算，核验采用更长积分和更多采样。",
        "无单位（档位）",WORKING_POINT_ONLY),
    "method": (
        "经验公式在阻尼开路时以 Handbook 式 (2.47)–(2.53) 为主，有限阻尼时用 Drung 式 (13)–(17) 及其阻抗和热噪声推广。Langevin 仿真按电路方程积分，直接提取工作点、传递系数、动态电阻、摆幅与白噪声。",
        "无单位（分类选项）","在数值仿真和多目标优化中选择本次使用的计算方式。"),
    "seed": (
        "用于生成 Langevin 热噪声序列的整数。相同设置与种子可复现同一随机序列。优化候选的采样使用独立种子。",
        "1（无量纲整数）",WORKING_POINT_ONLY),
    "area": (
        "填写实测或版图提取的有效面积。正值会覆盖拾取环几何计算的 Aeff，用于磁场与磁通的换算及磁场噪声计算。选择叠层结构时须填写。",
        "mm²（平方毫米）",BOTH_METHODS),
    "rdyn": (
        "填写同一工作点实测的动态电阻，即固定外加磁通下电压随偏置电流变化的斜率。程序用它折算读出电流噪声。留空时经验开路取 R，有限阻尼取 R/√2。",
        "Ω（欧姆）","仅在 经验公式中生效。Langevin 仿真会计算动态电阻。"),
    "bias": (
        "SQUID 总偏置电流 I_b 与单结临界电流 I₀ 的比值。若 I₀ = 10 µA，填 2 对应总偏置电流 20 µA。可填 0 < I_b/I₀ ≤ 10。留空则扫描寻找磁通响应斜率绝对值最大的偏置点。",
        "1（无量纲比值）",WORKING_POINT_ONLY+" 经验公式时留空。"),
    "budget": (
        "设置初始采样预算，范围为 4–8192。程序会补充典型点和整数回路数，再按需细化和补采，实际求值次数可能高于预算。",
        "个（初始采样预算）","仅用于多目标优化，两种计算方式均生效。"),
    "flux": (
        "以磁通量子 Φ₀ 为单位的外加工作磁通。0.25 表示四分之一个磁通量子。Langevin 仿真可设置 0 < Φa/Φ₀ < 0.5，用于求数值工作点及性能。",
        "1（无量纲比值）","Langevin 仿真可调。经验公式请保留默认值 0.25。"),
    "square": (
        "勾选后每个结的长宽联动为相等。取消勾选可分别填写结长和结宽，两个结均按同一组尺寸计算。",
        "无单位（开关）",BOTH_METHODS),
    "override_L": (
        "勾选后使用下方参数表提供的 SQUID 总电感 L（pH），用于 βL、噪声及能量灵敏度计算。未勾选时采用几何计算值。仿真中可再锁定 L，固定该行输入。",
        "无单位（开关）",BOTH_METHODS+" 叠层结构须勾选。"),
    "override_Mf": (
        "勾选后使用下方参数表提供的反馈互感 M_f（pH），用于计算产生一个磁通量子所需的反馈电流 ΔI_f。未勾选时采用几何计算值。仿真中可再锁定 M_f，固定该行输入。",
        "无单位（开关）",BOTH_METHODS+" 叠层结构须勾选。"),
}
MODEL_EMPTY_DEFAULTS = {
    "area":"留空，按几何计算有效面积。",
    "rdyn":"留空，经验公式采用工程近似。",
    "bias":"留空，数值模式自动扫描偏置。",
}

MODES = {"任意":"ignore","范围约束":"bound","尽量小":"min","尽量大":"max","尽量接近":"near"}
GROUPS = [
    ("Pickup 与辐条",("N","Dp","wp","dp","ws","ds","Ds","lam","Lj","L")),
    ("反馈单匝线",("wf","df","Df","Mf")),
    ("对称 Josephson 结",("jw","jl","Jc","I0","cs","C","R","Rd","T","gamma","bl","bc")),
    ("读出等效白噪声",("en","in")),
]

def number(text):
    v = float(text.strip())
    if isnan(v):
        raise ValueError("请填写数值或 inf。")
    return v

def fmt(value):
    return "—" if value is None else f"{value:.8g}" if isinstance(value,(int,float)) else str(value)

