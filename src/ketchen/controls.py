"""User-facing model and working-point descriptions."""
import json
from .parameters import OPTIONS, SPEC
from .fields import heading, fmt, METHODS, QUALITY

HELP = dict(
    damping="关闭后不需要 Rx、Cx、ESR、ESL，阻尼支路的谐振、反射与 Q 值留空。此开关不改变单结分流或环路阻尼 Rd。",
    heater="关闭后不需要加热膜和功率参数，加热器电阻及允许电流留空。加热器估算独立于 SQUID 工作点。",
    method="经验公式按 4.2 K、环路阻尼开路的手册拟合计算白噪声，适合初筛。有限 Rd 或指定偏置请选 Langevin，通过含热噪声的双结方程计算工作点。",
    quality="只影响 Langevin 的积分长度、统计块数和扫描密度。预览用于试算，标准用于常规比较，复核增加采样。候选回填沿用原档位。",
    seed="Langevin 热噪声序列的整数种子。相同档位、输入和种子可复算，换种子可检查统计波动。与优化抽样种子分开。",
    bias="两结总偏置电流除以单结临界电流 I₀。填 1.9 表示 Ib = 1.9 I₀。范围 0 < Ib/I₀ ≤ 10，留空自动扫描偏置。",
    flux="穿过 SQUID 的工作磁通除以磁通量子，取 0 到 0.5 之间的值，不含端点。默认 0.25。Langevin 在此处求电压对磁通的斜率。",
    rdyn="工作点小信号动态电阻 ∂V/∂Ib，单位 Ω，用来折算前置放大器电流噪声。经验法留空取单结分流电阻 R。Langevin 自动计算。",
    topology="每条支路先串联，再将相同支路并联。两串两并表示每支路两个孔、共两支路。每个主孔上的输入绕组始终串联。",
    shape="同一个主垫圈的孔与外缘同形。尺寸分别采用边长、直径或对边距。反馈辅助孔按方形计算。",
    pickup="片上单匝按内外尺寸求 Lp 和 Ap。外接时 Lp 留空逐点跟随 Li，引线电感另外填写。Ap 留空保留电感、磁通噪声和电流量，场相关结果显示横线。",
    fl="FL 用反馈磁通抵消 SQUID 信号。可串入辅助孔、绕在输入外侧、使用主孔独立层或通过悬挂闭环耦合。",
    cl="CL 通过辅助孔向超导输入回路注入反馈。直接耦合主孔时不能假设输入电流恒定。",
    lock="选择接入反馈电阻的工作绕组。FL 和 CL 都用闭合输入回路后的净互感。关闭正在使用的绕组会取消工作反馈，仍计算噪声。重新启用后请在这里重新选择工作反馈。",
    geometry="薄膜估计包含有限狭缝修正。手册宽垫圈采用宽环近似。历史版仅供已有方形版图对照。切换到圆形或正八边形时，历史版自动改为薄膜估计。",
    winding="全覆盖按绕组均匀覆盖狭缝估计自感和互感。逐匝模式按每匝中心位置估计覆盖比例，适合比较绕组宽度变化。",
    field="控制外场直接穿过主孔的贡献 As。对消时两孔正负相反，四孔按正负负正排列。屏蔽时忽略直接场，同向时各孔同号。",
    fl_scope="选择 FL 反馈绕组覆盖全部对应孔并串联，或只绕第一个孔。每处匝数由 Nf 指定。",
    cl_scope="选择 CL 反馈绕组覆盖全部对应孔并串联，或只绕第一个孔。输入辅助孔总数由 nPath 指定。",
    grounded="用于估算传输线基模。接地按四分之一波长，悬浮按二分之一波长。此项影响谐振筛查。",
    cp_penalty="默认仅提示寄生电容风险。启用时把本征噪声功率谱乘以 min(√(1+2Cp/C), 2)。仅用于敏感性分析，不能代替分布参数仿真。",
    reverse="以输入绕组为参考，正向时 At = AtExtra − Ap，反向取加号。直接场与变压器响应可能相消。",
    budget="限制检查的设计点个数。小网格逐点计算，连续域或大网格按种子抽样。预算耗尽未找到合格设计不能证明无解。",
    search_seed="决定优化时的抽样与邻点选择。复算时保持这个整数、预算和约束相同。完整枚举不依赖种子。",
    keep_steps="勾选后保持指定网格。取消后按关联量的步长和目标正容差尝试细化。等式反算量仍须在原区间内，可以不落在原格点。",
)
TITLES = dict(
    method="计算方式",
    quality="数值档位",
    seed="热噪声随机种子",
    rdyn="实测动态电阻 · Ω",
    bias="总偏置 Ib / I₀",
    flux="工作磁通 Φa / Φ₀",
    budget="搜索点数上限",
    search_seed="优化抽样种子",
    keep_steps="保持独立量指定步长",
)
TITLES.update({k: v[0] for k, v in OPTIONS.items()})
# Calibration overrides remain available through the scientific API only.
EDITOR_OPTIONS = {
    k: {code: name for code, name in choices.items() if code not in ("manual", "measured")}
    for k, (_, choices) in OPTIONS.items()
}


def check_editor_config(cfg):
    """Reject incompatible settings before mutating either editor."""
    ports = cfg.get("ports", {})
    if isinstance(ports, str):
        ports = json.loads(ports or "{}")
    if ports != {} or any(
        cfg[k] in (OPTIONS[k][1].get("manual"), OPTIONS[k][1].get("measured"))
        for k in ("fl", "cl", "lock")
    ):
        raise ValueError("此预设使用外部电感、互感或面积等校准设置。为避免改变计算结果，请用原版本复算，或新建几何参数预设。")
    for k, opts in EDITOR_OPTIONS.items():
        if cfg[k] not in opts.values():
            raise ValueError("无法识别预设中的" + TITLES[k])
    from .parameters import Config

    Config(
        **{
            k: next(code for code, name in opts.items() if name == cfg[k])
            for k, opts in EDITOR_OPTIONS.items()
        }
    )
    if cfg["method"] not in METHODS or cfg["quality"] not in QUALITY:
        raise ValueError("无法识别预设的计算方式或数值档位。")


def explain(data):
    if not isinstance(data, dict):
        return fmt(data)
    names = dict(
        candidate_origin="原优化候选记录（后续改参不沿用达标结论）",
        number="候选序号",
        status="搜索状态",
        request="搜索请求",
        grids="网格",
        checks="原约束判定",
        passed="原候选通过",
        rank="原排名依据",
        score="综合得分",
        distance="归一化偏差",
        baseline="目标基准",
        within="满足容差",
        deviations="绝对偏差",
        excesses="超出容差",
        inputs="原始独立量",
        branch_pH="支路电感矩阵 · pH",
        before_override_pH="覆盖前 · pH",
        loaded_pH="加载后 · pH",
        reduced_pH="消元后 · pH",
        field_mm2="有向面积 · mm²",
        lp_auto="Lp 自动匹配",
        ap_missing="Ap 未给定",
        R_over_Rd="R / Rd",
        raw_F="退化前本征磁通噪声 · µΦ₀/√Hz",
        fll_status="反馈状态",
        electrical_model="电学模型",
        method="计算方式",
        fixed_bias="指定偏置",
        ports="端口",
        rdyn_ohm="实测动态电阻 · Ω",
        solver="求解设置",
        config="模型设置",
        fixed="固定输入",
        ranges="搜索区间",
        constraints="约束",
        objectives="目标",
        pivots="等式反算",
        precision="折算精度",
        min="下限",
        max="上限",
        actual="实际步长",
        step="指定步长",
        count="格点数",
        pivot="反算",
        origin="网格原点",
    )
    lines = []
    for k, v in data.items():
        if k in ("ports", "source") and not v:
            continue
        name = heading(k) if k in SPEC else TITLES.get(k, names.get(k, k))
        if k in OPTIONS and not isinstance(v, (dict, list, tuple)):
            v = OPTIONS[k][1].get(v, v)
        if k in ("method", "quality"):
            v = next(
                (label for label, code in (METHODS if k == "method" else QUALITY).items() if code == v), v
            )
        if k == "ports" and isinstance(v, str):
            v = "顺序为 SQUID、输入、FL、CL。停用的端口用 1 pH 占位。"
        if isinstance(v, dict):
            text = "\n    " + explain(v).replace("\n", "\n    ") if v else "无"
        elif isinstance(v, (list, tuple)):
            text = (
                "\n".join(
                    "    ".join(map(fmt, row)) if isinstance(row, (list, tuple)) else fmt(row)
                    for row in v
                )
                if v and isinstance(v[0], (list, tuple))
                else "    ".join(map(fmt, v))
            )
        elif isinstance(v, bool):
            text = "是" if v else "否"
        else:
            text = fmt(v)
        lines.append(name + "    " + text)
    return "\n".join(lines)
