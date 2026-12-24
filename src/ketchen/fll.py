"""Low-frequency FLL range. All numbers use the units displayed by the editor."""

# Example hardware only. Old optimization presets keep these three inputs fixed.
FLL_DEFAULTS = dict(Vadc=1.0, Vmax=1.25, Rf=500.0)
ADC_FACTOR = 3.0
FLL_STATIC = ("Ga", "Phia", "BmaxA", "Badc")
FLL_KEYS = (
    "BmaxT",
    "BmaxA",
    "BminT",
    "BminA",
    "Badc",
    "Gt",
    "Ga",
    "Phit",
    "Phia",
    "Rmatch",
    "match",
    "span",
)

# Positive product identities in display units, for interval inversion and
# resolution conversion. G in mV/Phi0, Vadc in nV/sqrt(Hz), BF in nT/Phi0.
FLL_LINKS = [
    ("Ga", 0.001, {"Rf": 1, "If": 1}),
    ("Phia", 1e3, {"Vmax": 1, "Ga": -1}),
    ("BmaxA", 0.001, {"Phia": 1, "BF": 1}),
    ("Badc", ADC_FACTOR, {"Vadc": 1, "BF": 1, "Ga": -1}),
    ("BminT", 1.0, {"Bs": 1}),
    ("Gt", ADC_FACTOR, {"Vadc": 1, "Fs": -1}),
    ("Phit", 1e3, {"Vmax": 1, "Gt": -1}),
    ("BmaxT", 0.001, {"Phit": 1, "BF": 1}),
    ("Rmatch", 1e3, {"Gt": 1, "If": -1}),
    ("match", 1.0, {"Ga": 1, "Gt": -1}),
    ("match", 1.0, {"Rf": 1, "Rmatch": -1}),
    ("match", 1.0, {"BminT": 1, "Badc": -1}),
    ("match", 1.0, {"BmaxT": 1, "BmaxA": -1}),
    ("BmaxT", 1 / ADC_FACTOR, {"Vmax": 1, "BminT": 1, "Vadc": -1}),
    ("BmaxA", 1 / ADC_FACTOR, {"Vmax": 1, "Badc": 1, "Vadc": -1}),
    ("span", 1e9, {"BmaxA": 1, "BminA": -1}),
]


def static_limits(d, values):
    gain = d["Rf"] * values["If"] * 1e-3
    full_flux = 1e3 * d["Vmax"] / gain
    return dict(
        Ga=gain,
        Phia=full_flux,
        BmaxA=full_flux * values["BF"] * 0.001 if values["BF"] is not None else None,
        Badc=ADC_FACTOR * d["Vadc"] * values["BF"] / gain if values["BF"] is not None else None,
    )


def limits(d, values):
    v = static_limits(d, values)
    target = ADC_FACTOR * d["Vadc"] / values["Fs"]
    full_flux = d["Vmax"] * 1e3 / target
    actual = max(values["Bs"], v["Badc"]) if values["BF"] is not None else None
    v.update(
        Gt=target,
        Phit=full_flux,
        BmaxT=full_flux * values["BF"] * 0.001 if values["BF"] is not None else None,
        BminT=values["Bs"],
        BminA=actual,
        Rmatch=1e3 * target / values["If"],
        match=v["Ga"] / target,
        span=v["Phia"] * 1e6 / max(values["Fs"], ADC_FACTOR * d["Vadc"] / v["Ga"]),
    )
    return v


def range_status(v):
    if v["match"] < 1.0 - 1e-14:
        return "采集卡限制下限，未达到系统灵敏度"
    return "达到系统灵敏度"


def conditions(v):
    warnings = []
    if v["span"] is not None and v["span"] < 1.0:
        warnings.append("按 1 Hz 等效带宽，实际下限超过单侧满量程。请检查输出限幅、增益与带宽。")
    if v["match"] < 1.0 - 1e-14:
        warnings.append("实际增益低于三倍门槛所需值。满量程虽大，最小可测场受采集卡限制。")
    return warnings
