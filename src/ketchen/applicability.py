"""Shared rules for the simulator, optimizer and their visible fields."""
from .parameters import BASE, SPEC, independent_inputs, TOPO
from .fll import FLL_KEYS

COMMON = set(
    """d D wp a dp Dp wpick Lj
 Ni wi si gi h er
 Nf wf sf df Df kSus Nc wc sc dc Dc nPath
 jx jy Jc cs R Rd I0 C bl bc en in
 Rx Cx RhSheet lh wh th Ph Jh
 Vadc Vmax Rf BmaxA BminA match Ga Rmatch
 Bs Fs B F Vphi Vpp Ecoupled InFlux Z0""".split()
)


def inactive(cfg, dynamic, single):
    """single(key) is true only for a known count of one, never an open search axis."""
    off = set(BASE) - set(independent_inputs(cfg))
    if cfg.pickup == "external":
        off.add("wpick")
    else:
        off.difference_update(("Lp", "Ap"))  # derived values, available for inverse constraints
    if not cfg.heater:
        off.update(("Rh", "Iheat"))
    if not cfg.damping:
        off.update(("Qr", "reflection", "fRC"))
    if cfg.lock == "none":
        off.update((*FLL_KEYS, "Mf", "If", "Iload"))
    if dynamic:
        off.add("Vn_fit")
    else:
        off.update(("Rd", "Ib", "Vb", "noise_se"))
    for name in ("FL", "CL"):
        tag = name.lower()
        if getattr(cfg, tag) == "off":
            off.update(k for k in SPEC if k.endswith(name))
            continue
        one = (
            single("nPath") if name == "CL" and cfg.cl == "transformer" else TOPO[cfg.topology] == (1, 1)
        )
        if one:
            off.add("Maux" + tag[0])
        if one or getattr(cfg, tag + "_scope") == "first":
            off.add("Mpair" + tag[0])
    for tag in "ifc":
        if single("N" + tag):
            off.add("s" + tag)
    return off
