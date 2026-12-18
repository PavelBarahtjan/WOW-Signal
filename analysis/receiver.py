"""Compare readout hypotheses. No claim that a specific listing was used in 1977.

The deterministic prediction holds thermal variance at one with excess
power from the signal in the variance update. Gate on the signed residual's
magnitude. A second calculation keeps the variance fixed. Monte Carlo in
conditional.py uses noisy inputs and the actual running RMS equation.
"""

from .tables import write
from . import event as tp
import numpy as np
import math
from dataclasses import dataclass
from scipy.optimize import least_squares

ind = tp.ind
ch = tp.x[:, 1]
assert list(ch[56:69]) == [0, 6, 14, 26, 30, 19, 5, 0, 1, 1, 0, 0, 1]
before = np.arange(43, 49)
after = np.arange(71, 77)
quiet = np.arange(63, 69)
assert not ch[before].any() and not ch[after].any()
times = tp.t


@dataclass(frozen=True)
class Rule:
    name: str
    nb: int
    nr: int
    cut: float = 3.0
    frac: float = 0.4
    mode: str = "partial"
    post: bool = False


rules = [
    Rule("fixed", 1, 1, mode="none"),
    Rule("listing6", 6, 60),
    Rule("partial50", 50, 50),
    Rule("partial60", 60, 60),
    Rule("freeze6", 6, 60, mode="freeze"),
    Rule("freeze50", 50, 50, mode="freeze"),
    Rule("freeze60", 60, 60, mode="freeze"),
    Rule("post6", 6, 60, cut=5.0, mode="freeze", post=True),
    Rule("post50", 50, 50, cut=5.0, mode="freeze", post=True),
    Rule("cap6", 6, 60, frac=0.0),
    Rule("partial15", 15, 15),
    Rule("update50", 50, 50, cut=1.0e5, mode="freeze"),
]
byname = {q.name: q for q in rules}
kinds = ["steady", "traced", 60.0, "finite"]


def voltage(u, z, order, kind, shape="gauss", other_gain=1.0, phase=0.0, project=False):
    # Input powers in noise units. z = power at beam centre, time, FWHM.
    amp, bt, width = z

    def val(t0):
        if shape == "gauss":
            return tp.integrated(u, amp, t0, width, bt + phase, kind)
        x = u[:, None] + tp.dz
        return amp * (
            (
                tp.pulse(x - bt - phase, kind)
                * np.sinc(0.885892941 * (x - t0) / width) ** 2
            )
            @ tp.w
        )

    x = val(bt) - other_gain * val(bt + order * tp.gap)
    return np.abs(x) if project else x


def deterministic(signal, rule, variance=True):
    """Scalar reference model. Store signed output, entering and exiting states."""
    n = len(signal)
    ans = np.empty((n, 5))
    b = 0.0
    sd = 1.0
    for j, x in enumerate(signal):
        x = float(x)
        v = x - b
        z = v / sd
        b0, s0 = b, sd
        if rule.mode != "none":
            if abs(z) <= rule.cut:
                b += v / rule.nb
                dev = x - b if rule.post else v
                if variance:
                    sd = math.sqrt(((rule.nr - 1) * sd**2 + 1.0 + dev**2) / rule.nr)
            elif rule.mode == "partial":
                b += math.copysign(
                    (rule.cut * sd + rule.frac * (abs(v) - rule.cut * sd)) / rule.nb, v
                )
        ans[j] = [(x - b) / sd if rule.post else z, b0, s0, b, sd]
    return ans


def fit(
    rule,
    order,
    kind,
    shape="gauss",
    variance=True,
    project=False,
    other_gain=1.0,
    phase=0.0,
    u=times,
    expanded=False,
):
    def calc(z):
        q = voltage(u, z, order, kind, shape, other_gain, phase, project)
        return q, deterministic(q, rule, variance)

    def resid(z):
        a, m = calc(z)
        return m[ind, 0] - tp.y

    bounds = (
        ([8, -25, 20], [256, 21, 65]) if expanded else ([8, -25, 30], [160, 21, 46])
    )
    starts = [[31.0, -4.7, 38.0], [39.0, -1.0, 42.0], [34.0, -6.0, 34.0]]
    if order == -1 and rule.mode != "none":
        starts.append([27.0, -3.0, 36.0])
    if rule.cut > 1.0e3:
        starts.extend([[67.0, -2.0, 44.0], [140.0, -8.0, 33.0]])
    candidates = [
        least_squares(
            resid,
            st,
            bounds=bounds,
            ftol=1.0e-11,
            xtol=1.0e-10,
            gtol=1.0e-10,
            max_nfev=250,
        )
        for st in starts
    ]
    opt = min(candidates, key=lambda z: z.cost)
    amp, bt, width = opt.x
    a, m = calc(opt.x)
    use = before if order == -1 else after
    assert not ch[use].any()
    pred = abs(m[:, 0])
    peak = int(use[np.argmax(pred[use])])
    ix = np.flatnonzero(np.abs(u - (bt + order * tp.gap)) < 55)
    assert peak in ix or pred[peak] < 3.0
    rec = dict(
        rule=rule.name,
        order=order,
        kind=str(kind),
        shape=shape,
        variance="floor" if variance else "held",
        input="rectified" if project else "signed",
        relative_gain=other_gain,
        phase_s=phase,
        timing="sidereal" if u is times else "printed",
        expanded=int(expanded),
        amplitude=amp,
        center_s=bt,
        width_s=width,
        sse=2 * opt.cost,
        converged=int(opt.success),
        alternate_peak=pred[peak],
        peak_index=peak,
        wide_peak=pred[ix].max(),
        first_after=pred[63],
        after_max=pred[quiet].max(),
        after_min=pred[quiet].min(),
        previous=pred[56],
        base_at_6=m[57, 1],
        noise_at_6=m[57, 2],
        shift=(m[62, 3] - m[57, 1]) / m[57, 2],
        noise_after=m[62, 4],
        raw_step=a[63] - a[56],
    )
    return rec, a, m


def main(full=False):
    table = []
    history = []
    write("response_rules", [vars(r) for r in rules])
    for r in rules:
        for kind in kinds:
            for order in [-1, 1]:
                d, a, m = fit(r, order, kind)
                table.append(d)
                if r.name == "fixed" and kind != "finite":
                    check = tp.fit_model(kind, 0.0, order)
                    assert (
                        abs(d["alternate_peak"] - check["second_sample_peak"]) < 0.0002
                    )
                for j, t in enumerate(times):
                    history.append(
                        dict(
                            rule=r.name,
                            order=order,
                            kind=str(kind),
                            index=j,
                            seconds=t,
                            observed=ch[j],
                            input_signed=a[j],
                            output_signed=m[j, 0],
                            base_before=m[j, 1],
                            rms_before=m[j, 2],
                            base_after=m[j, 3],
                            rms_after=m[j, 4],
                        )
                    )
    write("responses", table)
    write("response_traces", history)
    if not full:
        return
    tests = []
    for name in [
        "listing6",
        "partial50",
        "partial60",
        "freeze6",
        "freeze50",
        "post6",
        "post50",
    ]:
        for kind in kinds:
            for order in [-1, 1]:
                for params in [
                    dict(shape="sinc"),
                    dict(variance=False),
                    dict(project=True),
                    dict(other_gain=0.9),
                    dict(other_gain=1.1),
                    dict(u=tp.dt),
                    dict(expanded=True),
                    dict(shape="sinc", project=True, other_gain=0.9),
                ]:
                    d, _, _ = fit(byname[name], order, kind, **params)
                    tests.append(d)
    write("response_checks", tests)
