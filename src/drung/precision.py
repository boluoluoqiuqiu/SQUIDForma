"""Engineering-unit increments and interval propagation for the search."""
from dataclasses import dataclass
from math import ceil, floor, inf, isfinite, log, pi, sqrt, ulp

from .fll import FLL_LINKS, FLL_KEYS
from .parameters import (
    DESIGN, NONNEG, K_C, K_I, K_L, KB, H, MU0, OUTPUT, PHI0, SPOKE_LINE_COUNT,
    DRUNG_DOMAIN, HANDBOOK_DOMAIN, LANGEVIN_DOMAIN, MAX_DAMPING_RATIO,
    effective_beta, geometry, pickup_shape_factor, slit,
)

PARAMETERS = DESIGN | OUTPUT

# Defaults describe search resolution or an objective dead band in the displayed unit.
# None of these values represents a measurement error or a fabrication specification.
UNIT_RESOLUTION = {
    "1":.001,"个":1,"mm":.01,"µm":.01,"nm":1,"mm²":.001,"pH":.1,"nH":.001,
    "µA":.01,"A/cm²":10,"fF":.1,"fF/µm²":.1,"Ω":.1,"K":.01,"h":.1,
    "nV/√Hz":.001,"pA/√Hz":.01,"fT/√Hz":.05,"µΦ₀/√Hz":.01,"µV/Φ₀":1,
    "µV":1,"nT/Φ₀":.01,"µA/Φ₀":.01,
}
DEFAULT_PRECISION = {key:UNIT_RESOLUTION.get(p.unit,.01) for key,p in PARAMETERS.items()}
DEFAULT_PRECISION.update(wp=.5,ws=.25,ds=.1,df=.1,wf=.1,lam=.5, gamma=.0001,
                         jw=.005,jl=.005,Rd=.5,Rf=1.,Vadc=.01,Vmax=.01,Gt=.01,Ga=.01,
                         BmaxT=.001,BmaxA=.001,Rmatch=1.,Phia=1.,Phit=1.,span=1000.)


def roundoff(a,b):
    finite = [abs(v) for v in (a,b) if isfinite(v)]
    return 32*ulp(max(finite,default=0.))


@dataclass(frozen=True)
class Grid:
    origin: float
    step: float
    lo: float
    hi: float

    @property
    def first(self):
        return ceil((self.lo-self.origin-roundoff(self.lo,self.origin))/self.step)

    @property
    def last(self):
        return floor((self.hi-self.origin+roundoff(self.hi,self.origin))/self.step)

    @property
    def size(self):
        return max(0,self.last-self.first+1)

    def at(self,index):
        return min(self.hi,max(self.lo,self.origin+index*self.step))

    def snap(self,value):
        index = round((value-self.origin)/self.step)
        return self.at(min(self.last,max(self.first,index)))

    def sample(self,limit):
        if self.size<=limit:
            return [self.at(i) for i in range(self.first,self.last+1)]
        return [self.at(self.first+round(i*(self.size-1)/(limit-1))) for i in range(limit)]


def interval_geometry(d,cfg,default_lj=True):
    """Conservative enclosure of geometry outputs, or exact when the inputs are fixed."""
    required = ("N","Dp","wp","ws","ds","lam","wf","df","Lj")
    if not all(k in d and all(isfinite(v) for v in d[k]) for k in required[:-1]):
        return {}
    n0,n1 = d["N"]
    lj0,lj1 = d.get("Lj",(8+n0,8+n1) if default_lj else (0.,inf))
    nominal = {k:d[k][0] for k in required[:-1]}
    if all(d[k][0]==d[k][1] for k in nominal):
        try:
            g = geometry({**nominal,"Lj":lj0},cfg)
        except (ValueError,ArithmeticError):
            return {}
        result = {k:(v,v) for k,v in g.items()}
        result["Lgeo"] = (g["Lgeo"],g["Lgeo"]+lj1-lj0)
        return result

    diam0,diam1 = (v*.001 for v in d["Dp"])
    w0,w1 = (v*1e-6 for v in d["wp"])
    s0,s1 = (v*1e-6 for v in d["ws"])
    g0,g1 = (v*1e-6 for v in d["ds"])
    wf0,wf1 = (v*1e-6 for v in d["wf"])
    df0,df1 = (v*1e-6 for v in d["df"])
    e0 = g0+2e-9*d["lam"][0]
    e1 = g1+2e-9*d["lam"][1]
    if n0<4 or min(w0,s0,e0,wf0,df0,diam0-w1)<=0:
        return {}
    # For a regular polygon, N tan(pi/N) decreases as N increases.
    q0,q1 = pickup_shape_factor(cfg.shape,n1),pickup_shape_factor(cfg.shape,n0)
    cp0,cp1 = q0*(diam0-w1),q1*(diam1-w0)
    ds0,ds1 = SPOKE_LINE_COUNT*s0+g0,SPOKE_LINE_COUNT*s1+g1
    de0,de1 = slit(ds0,e0),slit(ds1,e1)
    ap0,ap1 = q0*diam0*max(0.,diam0-2*w1)/4,q1*diam1*(diam1-2*w0)/4
    asp0,asp1 = (diam0-w1)*de0/2,(diam1-w0)*de1/2
    lp0 = max(0.,MU0*cp0/(2*pi)*(log(8*cp0/(pi*w1))-2))
    lp1 = max(0.,MU0*cp1/(2*pi)*(log(8*cp1/(pi*w0))-2))
    length0 = (diam0-w1)/2+n0*ds0/25
    length1 = (diam1-w0)/2+n1*ds1/25
    ls0 = pi*MU0/2*length0/max(log(12),log(4*ds1/e0))
    ls1 = pi*MU0/2*length1/max(log(12),log(4*ds0/e1))
    if cfg.feedback=="outer":
        cf0,cf1 = q0*(diam0+2*df0+wf0),q1*(diam1+2*df1+wf1)
    else:
        cf0 = q0*max(0.,diam0-2*w1-2*df1-wf1)
        cf1 = q1*max(0.,diam1-2*w0-2*df0-wf0)
    dfe0,dfe1 = slit(w0+wf0+df0,df0),slit(w1+wf1+df1,df1)
    mf1 = MU0*cf1/(2*pi)*max(0.,log(8*cf1/(pi*(wf0+2*dfe0)))-2)/n0 if cf1 else 0.
    result = {
        "Ap":(ap0*1e6,ap1*1e6),"Asp":(asp0*1e6,asp1*1e6),
        "A":(max(0.,ap0/n1-asp1)*1e6,max(0.,ap1/n0-asp0)*1e6),
        "Lpickup":(lp0*1e12,lp1*1e12),"Lsp":(ls0*1e12,ls1*1e12),
        "Lgeo":((lp0/n1**2+ls0/n1)*1e12+lj0,(lp1/n0**2+ls1/n0)*1e12+lj1),
        "Mgeo":(0.,mf1*1e12),"cp":(cp0*1e3,cp1*1e3),"cf":(cf0*1e3,cf1*1e3),
        "dse":(de0*1e6,de1*1e6),"dfe":(dfe0*1e6,dfe1*1e6),
    }
    if cfg.area_mm2 is not None:
        result["A"] = (cfg.area_mm2,cfg.area_mm2)
    return result


def power_links(cfg,solver,rd_range):
    dim = {"jw":2} if cfg.square else {"jw":1,"jl":1}
    links = [
        ("I0",.01,{"Jc":1,**dim}),("C",1.,{"cs":1,**dim}),
        ("gamma",K_I,{"T":1,"I0":-1}),("bl",K_L,{"L":1,"I0":1}),
        ("bc",K_C,{"I0":1,"R":2,"C":1}),("gb",K_I*K_L,{"T":1,"L":1}),
        ("Lf",1e9*(PHI0/(2*pi))**2/KB,{"T":-1}),
        ("BF",1e15*PHI0,{"A":-1}),("If",1e18*PHI0,{"Mf":-1}),
        ("B",1.,{"F":1,"BF":1}),("Bs",1.,{"Fs":1,"BF":1}),
        ("energy",PHI0**2/(2*H),{"F":2,"L":-1}),
        ("Es",PHI0**2/(2*H),{"Fs":2,"L":-1}),
        ("Vn",.001,{"F":1,"Vphi":1}),("fV",1000.,{"en":1,"Vphi":-1}),
    ]
    if solver.method=="fit":
        links += [("Vpp",1.,{"Vs":1}),("fI",1.,{"in":1,"Rdyn":1,"Vphi":-1}),
                  ("Mdyn",1e18*PHI0,{"Rdyn":1,"Vphi":-1})]
        if cfg.rdyn_ohm is None and rd_range is not None:
            if rd_range[0] == inf:
                links.append(("Rdyn",1.,{"R":1}))
            elif rd_range[1] < inf:
                links.append(("Rdyn",1/sqrt(2),{"R":1}))
    return links + FLL_LINKS


def sensitivity_limits(ranges,cfg,solver,axes,*,direct_only=False):
    """Upper derivative bounds for direct algebraic links, in display units."""
    jac = {key:{key:1.} for key in axes}

    def propagate(output,parts):
        if output in axes:
            return
        gradient = {}
        for child,factor in parts.items():
            for axis,d in jac.get(child,{}).items():
                gradient[axis] = gradient.get(axis,0.)+d*factor
        if gradient:
            jac[output] = gradient

    linear = {"dp":{"Dp":1.,"wp":.002},"Ds":{"ws":SPOKE_LINE_COUNT,"ds":1.},
              "Df":{"wp":1.,"wf":1.,"df":1.}}
    if cfg.square:
        linear["jl"] = {"jw":1.}
    for output, parts in linear.items():
        propagate(output,parts)
    if not cfg.override_L:
        propagate("L",{"Lj":1.})
    links = power_links(cfg,solver,ranges.get("Rd"))
    # A product of interval extrema across composite links can combine
    # incompatible designs. The optimizer probes those outputs locally.
    if direct_only:
        links = [link for link in links if link[0] in {"I0", "C", "Lf", "If", "Rdyn"}]
    ordered = sorted(links,key=lambda link:link[0]!="Rdyn")
    processed = set()
    for output,k,terms in ordered:
        if output in FLL_KEYS and output in processed:
            continue
        processed.add(output)
        if any(x not in ranges or not all(isfinite(v) for v in ranges[x])
               or ranges[x][0]<0 for x in terms):
            continue
        changes = {}
        for diff,power in terms.items():
            if diff not in jac:
                continue
            factor = k*abs(power)
            for x,w in terms.items():
                exponent = w-(x==diff)
                lo,hi = ranges[x]
                if exponent<0 and lo<=0:
                    factor = None
                    break
                factor *= (lo if exponent<0 else hi)**exponent
            if factor is not None and isfinite(factor):
                changes[diff] = factor
        propagate(output,changes)
    propagate("BminA",{"BminT":1.,"Badc":1.})
    return {(key,axis):slope for key,parts in jac.items() for axis,slope in parts.items()
            if slope>0}


GEOMETRY_INPUTS = ("N","Dp","wp","ws","ds","lam","wf","df")
GEOMETRY_SOURCES = {
    "Ap":("N","Dp","wp"),"Asp":("Dp","wp","ws","ds","lam"),
    "cp":("N","Dp","wp"),"cf":("N","Dp","wp","wf","df"),
    "Lpickup":("N","Dp","wp"),"Lsp":("N","Dp","wp","ws","ds","lam"),
    "Lgeo":("N","Dp","wp","ws","ds","lam","Lj"),"dse":("ws","ds","lam"),
    "dfe":("wp","wf","df"),
}


class NoCommonDomain(ValueError):
    """Input domains are known to be disjoint."""


@dataclass(frozen=True)
class DomainConflict:
    existing: tuple | None
    implied: tuple | None
    inputs: frozenset
    reason: str


def interval_text(span):
    a,b = span
    return f"{a:.12g}" if a==b else f"[{a:.12g}, {b:.12g}]"


def conflict_text(conflicts,inputs=None,limit=4):
    lines,seen = [],set()
    for key,item in conflicts.items():
        names = tuple(k for k in PARAMETERS if k in item.inputs)
        signature = (names,item.reason)
        if signature in seen:
            continue
        seen.add(signature)
        p = PARAMETERS[key]
        line = (f"{p.label}（{p.symbol}，{p.unit}）的区间 {interval_text(item.existing)} "
                f"与 {interval_text(item.implied)} 无公共域。" if item.existing is not None
                else f"{p.label} 相关输入没有公共可用域。")
        line += f"\n原因：{item.reason.rstrip('。')}。"
        if names:
            fields = "、".join(f"{PARAMETERS[k].symbol}={interval_text(inputs[k])} {PARAMETERS[k].unit}"
                             if inputs and k in inputs else PARAMETERS[k].symbol for k in names)
            line += "\n相关输入：" + fields + "。"
        lines.append(line)
        if len(lines)==limit:
            break
    return "\n\n".join(lines)


def infer_ranges(initial,constraints,cfg,solver,guards=None,*,default_lj=True,model_domain=False):
    """Intersect conservative intervals and propagate algebra in both directions."""
    d = dict(initial)
    conflicts = {}
    guards = guards or {}
    origins = {k:({k},{k}) for k in initial}

    def sources(keys):
        return frozenset().union(*(a|b for k in keys for a,b in [origins.get(k,(set(),set()))]))

    def merge(key,contender,tolerance=0.,where=(),reason="参数关联式"):
        a,b = d.get(key,(-inf,inf))
        low_source,high_source = origins.get(key,(frozenset(),frozenset()))
        came_from = frozenset(where)
        lo,hi = max(a,contender[0]),min(b,contender[1])
        if lo>hi:
            if lo-hi>max(tolerance,roundoff(lo,hi)):
                if key in PARAMETERS:
                    opposing = high_source if contender[0]>b else low_source
                    conflicts.setdefault(key,DomainConflict((a,b),contender,came_from|opposing,reason))
                return
            # Preserve a user-specified exact endpoint across arithmetic roundoff.
            value = b if b<contender[0] else a
            lo=hi=value
        d[key] = (lo,hi)
        origins[key] = (came_from if lo>a else low_source,came_from if hi<b else high_source)

    def known(key):
        return key in d and all(isfinite(v) for v in d[key])

    def equation_label(keys):
        return "、".join(PARAMETERS[k].symbol for k in keys) + " 的关联式"

    def linear(terms,constant=0.):
        for key,k in terms.items():
            others = {x:-c/k for x,c in terms.items() if x!=key}
            if not all(x in d for x in others):
                continue
            spans = [sorted((u*c,v*c)) for x,c in others.items() for u,v in [d[x]]]
            offset = constant/k
            scale = max([abs(offset)]+[abs(v) for pair in spans for v in pair if isfinite(v)])
            low,high = offset+sum(a for a,_ in spans),offset+sum(b for _,b in spans)
            if low==low and high==high:
                merge(key,(low,high),roundoff(scale,0.),sources(others),equation_label(terms))

    def powers(key,coefficient,terms,relation,positive=False):
        if positive:
            # Closed interval enclosure for strictly positive factors. This
            # also handles one-sided equipment bounds, e.g. G_act >= G_th.
            lo=hi=coefficient
            try:
                for x,w in terms.items():
                    a,b = d.get(x,(0.,inf))
                    if b<=0 or a==inf:
                        return
                    a = max(0.,a)
                    lo *= (a if w>0 else b)**w
                    hi *= (b**w if w>0 else (a**w if a else inf))
            except OverflowError:
                return
            if lo==lo and hi==hi:
                # The FLL has redundant relations. Do not erode a valid grid
                # endpoint by a few ulps on every pass through a closed cycle.
                old = d.get(key,(-inf,inf))
                if lo!=hi:
                    if abs(lo-old[0])<=roundoff(lo,old[0]):
                        lo = old[0]
                    if abs(hi-old[1])<=roundoff(hi,old[1]):
                        hi = old[1]
                merge(key,(lo,hi),where=sources(terms),reason=relation)
            return
        if not all(known(k) and d[k][0]>=0 and (w>=0 or d[k][0]>0) for k,w in terms.items()):
            return
        lo=hi=coefficient
        for x,w in terms.items():
            try:
                a,b = sorted(v**w for v in d[x])
            except OverflowError:
                return
            lo*=a
            hi*=b
        if isfinite(lo) and isfinite(hi):
            merge(key,(lo,hi),where=sources(terms),reason=relation)

    equations = [
        {"dp":1,"Dp":-1,"wp":.002},
        {"Ds":1,"ws":-SPOKE_LINE_COUNT,"ds":-1},
        {"Df":1,"wp":-1,"wf":-1,"df":-1},
    ]
    if cfg.square:
        equations.append({"jl":1,"jw":-1})
    if not cfg.override_L:
        equations.append({"L":1,"Lgeo":-1})
    if not cfg.override_Mf:
        equations.append({"Mf":1,"Mgeo":-1})
    if solver.method=="fit" and cfg.rdyn_ohm is not None:
        merge("Rdyn",(cfg.rdyn_ohm,cfg.rdyn_ohm),reason="模型页实测动态电阻")
    if cfg.area_mm2 is not None:
        merge("A",(cfg.area_mm2,cfg.area_mm2),reason="模型页有效面积覆盖值")
    for key,b in constraints.items():
        merge(key,(b.lo,b.hi),where=(key,),reason="用户填写的范围")
    for key in DESIGN:
        merge(key,(4. if key=="N" else 0.,inf),reason="参数的物理允许范围")
    if model_domain:
        for key in (*FLL_KEYS,"Bs","Fs","BF","If"):
            merge(key,(0.,inf),reason="磁场、磁通、灵敏度和 FLL 增益的幅值必须为正")
    for key,b in guards.items():
        merge(key,b,where=sources(GEOMETRY_INPUTS+tuple(DESIGN)),reason="固定设计的模型计算值")
    rd_lo,rd_hi = d["Rd"]
    open_only = rd_lo == inf
    domain, domain_name, strict_lower, strict_upper = {}, "", (), ()
    if model_domain:
        if solver.method == "langevin":
            domain,domain_name = LANGEVIN_DOMAIN,"Langevin 数值工作区"
            strict_upper = ("gamma",)
        elif open_only:
            domain,domain_name = HANDBOOK_DOMAIN,"Handbook 开路拟合工作区"
            strict_lower,strict_upper = ("bl","gb"),("gamma",)
        elif rd_hi < inf:
            domain,domain_name = DRUNG_DOMAIN,"Drung 有限阻尼经验工作区"
            strict_lower,strict_upper = ("gb",),("gb",)
        else:
            # Both finite Rd and the separate open circuit branch are allowed.
            domain,domain_name = {"bc":(0.,1.),"gb":(0.,1.25)},"经验公式联合工作区"
            strict_lower = ("gb",)
        for key,span in domain.items():
            merge(key,span,reason=domain_name)
    links = power_links(cfg,solver,d.get("Rd"))
    if model_domain:
        links.append(("gb",1.,{"gamma":1,"bl":1}))
    for _ in range(10):
        previous = d.copy()
        for relation in equations:
            linear(relation)
        if default_lj and "Lj" not in initial and "Lj" not in constraints and known("N"):
            merge("Lj",tuple(v+8 for v in d["N"]),where=sources(("N",)),reason="结连线电感预估 8 + N")
        for key,b in interval_geometry(d,cfg,default_lj).items():
            inputs = GEOMETRY_SOURCES.get(key,GEOMETRY_INPUTS)
            merge(key,b,where=sources(inputs),reason="Drung 几何关系与版图设置")
        n = d.get("N",(-inf,inf))
        if n[0]==n[1] and n[0]>=4 and isfinite(n[0]):
            number = n[0]
            linear({"Lgeo":1.,"Lpickup":-1./number**2,"Lsp":-1./number,"Lj":-1.})
            if cfg.area_mm2 is None:
                linear({"A":1.,"Ap":-1./number,"Asp":1.})
        if cfg.shape=="circular" or n[0]==n[1] and isfinite(n[0]) and n[0]>=4:
            q = pickup_shape_factor(cfg.shape,n[0])
            linear({"cp":1.,"Dp":-q,"wp":q*.001})
            if cfg.feedback=="outer":
                linear({"cf":1.,"Dp":-q,"df":-q*.002,"wf":-q*.001})
            else:
                linear({"cf":1.,"dp":-q,"df":q*.002,"wf":q*.001})
        if d["bc"][1]==0.:
            merge("C",(0.,0.),where=sources(("bc",)),reason="I₀ 和 R 为正，βc = 0 要求 C = 0")
        if d["C"][1]==0.:
            merge("cs",(0.,0.),where=sources(("C",)),reason="结面积为正，C = 0 要求 cJJ = 0")
        for key,factor,terms in links:
            if key in FLL_KEYS and not model_domain:
                continue
            positive = model_domain and (key in FLL_KEYS or key in ("Bs","BF","If"))
            relation = equation_label((key,*terms))
            powers(key,factor,terms,relation,positive)
            # Rearrange each positive monomial without dividing by a possible zero.
            for x,w in terms.items():
                others = {z:-a/w for z,a in terms.items() if z!=x}
                powers(x,factor**(-1/w),{key:1/w,**others},relation,positive)
        if model_domain:
            # max(x,y) can constrain both upper bounds. Its lower bound
            # constrains a particular operand only when the other cannot meet it.
            reason = "B_min,act = max(B_min,th, B_ADC)，B_min,th = √S_B,sys"
            left,right = d["BminT"],d["Badc"]
            merge("BminA",(max(left[0],right[0]),max(left[1],right[1])),
                  where=sources(("BminT","Badc")),reason=reason)
            minimum,maximum = d["BminA"]
            for side,other in (("BminT","Badc"),("Badc","BminT")):
                dominates = d["match"][0]>=1 if side=="BminT" else d["match"][1]<=1
                required = minimum if dominates or d[other][1]+roundoff(d[other][1],minimum)<minimum else 0.
                merge(side,(required,maximum),where=sources(("BminA",other,"match")),reason=reason)
                if dominates:
                    merge("BminA",d[side],where=sources((side,"match")),reason=reason)
            if conflicts:
                break
        if "bl" in d:
            if open_only:
                linear({"beff":1,"bl":-1})
            elif model_domain and solver.method == "fit" and known("bl"):
                b_lo,b_hi = d["bl"]
                r_lo,r_hi = d["R"]
                rd_lo,rd_hi = d["Rd"]
                fast_bound = (effective_beta(b_lo,r_hi/rd_lo if rd_lo>0 else inf,1/pi),
                              effective_beta(b_hi,r_lo/rd_hi if rd_hi>0 else inf,1/pi))
                merge("beff",fast_bound,where=sources(("bl","R","Rd")),reason="Drung 并联阻抗关系")
        if model_domain and solver.method == "langevin" and not open_only:
            merge("Rd",(d["R"][0]/MAX_DAMPING_RATIO,inf),where=sources(("R",)),
                  reason="Langevin 数值区要求 R/R_damping≤30")
            if d["Rd"][1] < inf:
                merge("R",(0.,MAX_DAMPING_RATIO*d["Rd"][1]),where=sources(("Rd",)),
                      reason="Langevin 数值区要求 R/R_damping≤30")
        quad = ("F","fV","fI")
        if all(known(k) and d[k][0]>=0 for k in quad):
            merge("Fs",tuple(sqrt(sum(d[k][i]**2 for k in quad)) for i in (0,1)),
                  where=sources(quad),reason="系统磁通白噪声平方和")
        if known("Fs") and d["Fs"][0]>=0:
            for k in quad:
                others = [x for x in quad if x!=k]
                if all(known(x) and d[x][0]>=0 for x in others):
                    low = d["Fs"][0]**2-sum(d[x][1]**2 for x in others)
                    high = d["Fs"][1]**2-sum(d[x][0]**2 for x in others)
                    error = roundoff(high,d["Fs"][1]**2)
                    if high>=-error:
                        merge(k,(sqrt(max(0.,low-error)),sqrt(max(0.,high+error))),
                              where=sources(("Fs",*others)),reason="系统磁通白噪声平方和")
                    else:
                        conflicts.setdefault("Fs",DomainConflict(d["Fs"],
                            (sqrt(sum(d[x][0]**2 for x in others)),inf),
                            sources(("Fs",*others)),"系统磁通白噪声平方和"))
        if d==previous:
            break
    if model_domain:
        for key in (*FLL_KEYS,"Bs","Fs","BF","If"):
            if d[key][1]<=0 or d[key][0]==inf:
                conflicts.setdefault(key,DomainConflict(d[key],(0.,inf),sources((key,)),
                                                        "物理幅值必须为正有限数"))
    for key in DESIGN.keys() & d.keys():
        lo,hi = d[key]
        if key=="N":
            if hi<4 or isfinite(lo) and isfinite(hi) and ceil(max(4,lo))>floor(hi):
                conflicts.setdefault(key,DomainConflict(d[key],(4.,inf),sources((key,)),
                                                         "并联回路数必须有至少一个可用整数"))
        elif key!="dp" and (hi<0 or hi==0 and key not in NONNEG or lo==inf and key!="Rd"):
            physical = (0.,inf)
            conflicts.setdefault(key,DomainConflict(d[key],physical,sources((key,)),
                "该参数必须是非负有限数" if key in NONNEG else "该参数必须是正有限数"))
    if "dp" in d and d["dp"][1]<=0:
        conflicts.setdefault("dp",DomainConflict(d["dp"],(0.,inf),sources(("dp","Dp","wp")),
                                                "几何要求 Dₚ > 2wₚ"))
    if {"ws","ds"}<=d.keys():
        w,g,p = d["ws"],d["ds"],d.get("lam",(0.,inf))
        required = (g[0]+.003*p[0],inf)
        if w[1]<=required[0]:
            conflicts.setdefault("ws",DomainConflict(w,required,sources(("ws","ds","lam")),
                                                    "共面几何要求 wₛ > dₛ + 0.003λL（按界面单位）"))
    if not conflicts and all(known(k) and d[k][0]==d[k][1] for k in GEOMETRY_INPUTS):
        try:
            exact = {k:d[k][0] for k in GEOMETRY_INPUTS}
            geometry({**exact,"Lj":max(0.,d.get("Lj",(0.,inf))[0])},cfg)
        except (ValueError,ArithmeticError) as exc:
            conflicts["A"] = DomainConflict(None,None,sources(GEOMETRY_INPUTS),str(exc))
    for keys,index in ((strict_lower,0),(strict_upper,1)):
        for key in keys:
            edge = domain[key][index]
            other_end = d[key][1-index]
            if (index == 0 and other_end <= edge) or (index == 1 and other_end >= edge):
                conflicts.setdefault(key,DomainConflict(d[key],domain[key],sources((key,)),
                    f"{domain_name}要求 {PARAMETERS[key].symbol} {'>' if index==0 else '<'} {edge:g}"))
    return d,conflicts
