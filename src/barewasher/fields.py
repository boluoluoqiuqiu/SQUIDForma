"""Field definitions shared between the Qt editor and the preset library."""
from math import isnan

METHODS = {"经验公式": "fit", "Langevin 仿真": "langevin"}
SHAPES = {"方形": "square", "圆形": "circle", "正八边形": "octagon"}
QUALITY = {"预览": "preview", "标准": "standard", "核验": "verify"}
MODEL_DEFAULTS = dict(
    full_plane=False,
    keep_steps=False,
    shape="方形",
    method="经验公式",
    quality="标准",
    area="",
    rdyn="",
    square=True,
    override_L=False,
    override_Mf=False,
    seed="5489",
    budget="128",
    bias="",
    flux="0.25",
    ground=False,
    penetration=False,
    film=False,
    kinetic=False,
    grounded=False,
    ground_slit_ph="",
    london_nm="",
    coil_nm="",
    thickness_nm="",
    coil_thickness_nm="",
    kinetic_ph="",
    squares="",
)
OPTIONS = [
    ("full_plane", "整片地平面 · 外部 L/A/M", True),
    ("ground", "局部地平面 · 缝下", True),
    ("ground_slit_ph", "含地平面的缝电感 · pH", None),
    ("penetration", "London 穿透修正", True),
    ("london_nm", "垫圈 λ · nm", None),
    ("coil_nm", "反馈线 λ · nm", None),
    ("grounded", "线圈内端接垫圈 · 谐振估计", True),
    ("film", "有限膜厚修正", True),
    ("thickness_nm", "垫圈金属厚度 · nm", None),
    ("coil_thickness_nm", "反馈线金属厚度 · nm", None),
    ("kinetic", "计入额外动能电感", True),
    ("kinetic_ph", "提取的 Lk · pH", None),
    ("squares", "或薄膜等效方块数 · □", None),
]
DEPENDENCIES = {
    "ground_slit_ph": "ground",
    "london_nm": "penetration",
    "coil_nm": "penetration",
    "thickness_nm": "film",
    "coil_thickness_nm": "film",
    "kinetic_ph": "kinetic",
    "squares": "kinetic",
}
BOTH_METHODS = "经验公式和 Langevin 仿真均生效。"
WORKING_POINT_ONLY = "仅在 Langevin 仿真中生效。"
# Each entry contains the meaning, input unit and applicability for the sidebar.
MODEL_FIELD_HELP = {
    "keep_steps": ("勾选后，独立量采用本行指定步长，不再因关联量步长或目标容差加密。未勾选时自动取较细步长。两种模式均检查约束和目标容差。等式反算量可能不落格。", "开关", "仅优化"),
    "shape": ("垫圈、中心孔和每一反馈匝同形同心。方形填边长，圆形填直径，正八边形填对边距。", "分类", BOTH_METHODS),
    "full_plane": ("整片地平面可能改变聚焦、电感和耦合。使用同一版图的外部 L、Aeff、Mf，其他几何量仅供参考。", "开关", BOTH_METHODS),
    "ground": ("仅指狭缝下方有局部地平面。启用后输入该结构的缝电感。全局屏蔽需另提供 L、Aeff、Mf。", "开关", BOTH_METHODS),
    "ground_slit_ph": ("在相同几何、地平面条件下提取，替代无地平面式，不重复叠加。", "pH", "局部地平面"),
    "penetration": ("微带高度修正 h*=h+λw+λf，影响反馈自感和谐振。Handbook 表 5.1。", "开关", BOTH_METHODS),
    "london_nm": ("垫圈在工作温度下的 London 穿透深度。", "nm", "启用穿透修正时必填"),
    "coil_nm": ("线圈材料的穿透深度。留空采用垫圈值。", "nm", "穿透修正"),
    "film": ("微带两侧分别用 λ coth(t/λ)，要求同时启用穿透修正。单侧表面阻抗近似，参见模型文档。", "开关", BOTH_METHODS),
    "thickness_nm": ("实际垫圈膜厚，用于有限厚度和薄膜动能模型。", "nm", "膜厚修正"),
    "coil_thickness_nm": ("反馈线金属膜厚，留空与垫圈相同。", "nm", "膜厚修正"),
    "kinetic": ("两种途径选一。外部 Lk 或薄膜有效方块数。覆盖总 L 时仅影响估计列。", "开关", BOTH_METHODS),
    "kinetic_ph": ("外部提取的 SQUID 附加动能电感，排除已含的项。", "pH", "动能电感"),
    "squares": ("Handbook p.187，Lk≈μ₀ λ² N□/t，t<λ、宽度远大于膜厚。由电流分布或已知线段确定 N□。", "1", "膜厚、London 和动能均开启"),
    "grounded": ("仅影响反馈局部谐振的波长假设。浮置为半波，接垫圈为四分之一波。", "开关", BOTH_METHODS),
    "quality": (
        "控制 Langevin 数值计算的积分时间、采样数等设置。预览用时较短，标准适合一般计算，核验采用更长积分和更多采样。",
        "无单位（档位）",
        WORKING_POINT_ONLY,
    ),
    "method": (
        "开路用 Handbook 式 (2.47)–(2.53)，有限阻尼用 Drung 式 (13)–(17) 及其推广，要求 βc≤1。有限阻尼下 Langevin 可算至 βc=2.5。Langevin 仿真按电路方程积分，直接提取工作点、传递系数、动态电阻、摆幅与白噪声。",
        "无单位（分类选项）",
        "在数值仿真和多目标优化中选择本次使用的计算方式。",
    ),
    "seed": ("用于生成 Langevin 热噪声序列的整数。相同设置与种子可复现同一随机序列。优化候选的采样使用独立种子。", "1（无量纲整数）", WORKING_POINT_ONLY),
    "area": (
        "填写实测或版图提取的有效面积。正值会覆盖垫圈几何计算的 Aeff，用于磁场与磁通的换算及磁场噪声计算。三种外形均可留空按几何估算，整片地平面须填写。",
        "mm²（平方毫米）",
        BOTH_METHODS,
    ),
    "rdyn": (
        "填写同一工作点实测的动态电阻，即固定外加磁通下电压随偏置电流变化的斜率。程序用它折算读出电流噪声。留空时经验开路取 R，有限阻尼取 R/√2。",
        "Ω（欧姆）",
        "仅在 经验公式中生效。Langevin 仿真会计算动态电阻。",
    ),
    "bias": (
        "SQUID 总偏置电流 I_b 与单结临界电流 I₀ 的比值。若 I₀ = 10 µA，填 2 对应总偏置电流 20 µA。可填 0 < I_b/I₀ ≤ 10。留空则扫描寻找磁通响应斜率绝对值最大的偏置点。",
        "1（无量纲比值）",
        WORKING_POINT_ONLY + " 经验公式时留空。",
    ),
    "budget": (
        "设置初始采样预算，范围为 4–8192。程序会补充典型点和整数反馈匝数，再按需细化和补采，实际求值次数可能高于预算。",
        "个（初始采样预算）",
        "仅用于多目标优化，两种计算方式均生效。",
    ),
    "flux": (
        "以磁通量子 Φ₀ 为单位的外加工作磁通。0.25 表示四分之一个磁通量子。Langevin 仿真可设置 0 < Φa/Φ₀ < 0.5，用于求数值工作点及性能。",
        "1（无量纲比值）",
        "Langevin 仿真可调。经验公式请保留默认值 0.25。",
    ),
    "square": ("勾选后每个结的长宽联动为相等。取消勾选可分别填写结长和结宽，两个结均按同一组尺寸计算。", "无单位（开关）", BOTH_METHODS),
    "override_L": (
        "勾选后使用下方参数表提供的 SQUID 总电感 L（pH），用于 βL、噪声及能量灵敏度计算。未勾选时采用几何计算值。仿真中可再锁定 L，固定该行输入。",
        "无单位（开关）",
        BOTH_METHODS + "",
    ),
    "override_Mf": (
        "勾选后使用下方参数表提供的反馈互感 M_f（pH），用于计算产生一个磁通量子所需的反馈电流 ΔI_f。未勾选时采用几何计算值。仿真中可再锁定 M_f，固定该行输入。",
        "无单位（开关）",
        BOTH_METHODS + "",
    ),
}
MODEL_EMPTY_DEFAULTS = {
    "area": "留空，按几何计算有效面积。",
    "rdyn": "留空，经验公式采用工程近似。",
    "bias": "留空，数值模式自动扫描偏置。",
}

MODES = {"任意": "ignore", "范围约束": "bound", "尽量小": "min", "尽量大": "max", "尽量接近": "near"}
GROUPS = [
    ("裸垫圈", ("d", "D", "wp", "a", "Lj", "L")),
    ("反馈绕组", ("Nf", "wf", "sf", "gap", "reserve", "h", "er", "fringe", "Mf")),
    ("对称 Josephson 结", ("jw", "jl", "Jc", "I0", "cs", "C", "R", "Rd", "T", "gamma", "bl", "bc")),
    ("读出等效白噪声", ("en", "in")),
]


def number(text):
    v = float(text.strip())
    if isnan(v):
        raise ValueError("请填写数值或 inf。")
    return v


def fmt(value):
    return "—" if value is None else f"{value:.8g}" if isinstance(value, (int, float)) else str(value)
