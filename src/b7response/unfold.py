"""Unfolding measured PicoDAQ spectra with the absolute response matrices.

Forward model, per DAQ channel:

    y[j] = sum_s w_s * (T_s @ R_s @ G) [j, :] . phi

with s the detector amplitude states (two-state gain finding, see
docs/notes/decisions.md), R_s the response matrix smeared with that state's
resolution (cm^2 per deposited bin), T_s the deposited-MeV -> recorded-mV
overlap rebinning at that state's gain, G an optional incident-bin merger,
and phi the incident fluence per (merged) bin in cm^-2.

MLEM (Richardson-Lucy) keeps phi non-negative; iteration stops at the
Poisson discrepancy (chi^2/ndof <= 1), on a plateau, or at max_iter.
Statistical errors come from Poisson bootstrap replicas of the measured
spectrum, re-unfolded with the same iteration count.

X-rays (incident 1-100 keV) deposit below both channels' trigger thresholds,
so this data cannot constrain the X-ray flux; the xray matrix is refused
with an explanation rather than silently returning zeros.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .matrix import ResponseMatrix

ALPHA_PEAK_MEV = 8.299  # DT (n,alpha0) full-energy deposit assumed for gain


# ---------------------------------------------------------------- h5 loading

@dataclass
class H5Channel:
    """One channel of a raw PicoDAQ .h5 file (amplitudes as magnitudes)."""

    name: str
    channel: str
    amplitude_mv: np.ndarray  # bin centres, uniform
    counts: np.ndarray
    duration_s: float
    trigger_mv: float
    roi_mv: tuple[float, float]
    range_mv: float
    rate_time_s: np.ndarray
    rate_total: np.ndarray
    rate_roi: np.ndarray
    notes: str

    @property
    def edges_mv(self) -> np.ndarray:
        step = float(np.median(np.diff(self.amplitude_mv)))
        return np.concatenate([
            self.amplitude_mv - 0.5 * step, [self.amplitude_mv[-1] + 0.5 * step]
        ])

    @property
    def mean_rate_cps(self) -> float:
        return float(self.counts.sum()) / self.duration_s


def load_h5_channel(path: str | Path, channel: str = "a") -> H5Channel:
    import h5py

    path = Path(path)
    with h5py.File(path, "r") as f:
        g = f[f"channel {channel}"]
        sp = g["spectrum"][...]
        rate = g["rate"][...]
        roi = np.abs(np.asarray(g.attrs["roi [mV]"], float))
        return H5Channel(
            name=path.stem,
            channel=channel,
            amplitude_mv=np.abs(sp["amplitude [mV]"].astype(float)),
            counts=sp["counts"].astype(float),
            duration_s=float(f.attrs["duration [s]"]),
            trigger_mv=abs(float(g.attrs["trigger [mV]"])),
            roi_mv=(float(roi.min()), float(roi.max())),
            range_mv=abs(float(g.attrs["range [mV]"])),
            rate_time_s=rate["time [s]"].astype(float),
            rate_total=rate["total counts"].astype(float),
            rate_roi=rate["roi counts"].astype(float),
            notes=str(f.attrs.get("rosy notes", "")),
        )


# ------------------------------------------------------------- gain states

@dataclass
class GainState:
    gain_mv_per_mev: float
    weight: float
    relative_sigma: float  # within-state sigma / centroid


def _gauss(x, a, mu, s, b):
    return a * np.exp(-0.5 * ((x - mu) / s) ** 2) + b


def _gauss2(x, a1, m1, s1, a2, m2, s2, b):
    return (a1 * np.exp(-0.5 * ((x - m1) / s1) ** 2)
            + a2 * np.exp(-0.5 * ((x - m2) / s2) ** 2) + b)


def fit_states(
    run: H5Channel,
    search_mv: tuple[float, float],
    alpha_peak_mev: float = ALPHA_PEAK_MEV,
) -> tuple[list[GainState], dict]:
    """One- then two-Gaussian fit of the DT alpha peak -> amplitude states.

    The second state is kept only when it clearly improves the fit and is
    resolved (>2 % separation, weight within [0.05, 0.95]).
    """
    from scipy.optimize import curve_fit

    amp, cnt = run.amplitude_mv, run.counts
    sel = (amp >= search_mv[0]) & (amp <= search_mv[1])
    x, y = amp[sel], cnt[sel]
    if y.sum() < 1000:
        raise RuntimeError(f"too few counts in alpha search window {search_mv}")
    smooth = np.convolve(y, np.ones(15) / 15, "same")
    mu0 = float(x[np.argmax(smooth)])
    # fit only around the located peak: +-12 % covers both amplitude states
    # without the top of the three-alpha band further left
    core = (x > 0.88 * mu0) & (x < 1.12 * mu0)
    x, y, smooth = x[core], y[core], smooth[core]

    p1, _ = curve_fit(_gauss, x, y, p0=[smooth.max(), mu0, 12.0, np.median(y)],
                      maxfev=20000)
    chi1 = float(np.sum((y - _gauss(x, *p1)) ** 2 / np.maximum(y, 1.0)))

    # the low amplitude state sits 2-13 % below the high one (two-state
    # finding, docs/notes/decisions.md); state widths stay below ~4.5 %
    mu1, s1g = abs(p1[1]), min(abs(p1[2]), 0.045 * abs(p1[1]))
    seeds = [max(p1[0], 1.0), mu1, s1g,
             0.6 * max(p1[0], 1.0), 0.93 * mu1, s1g, max(p1[3], 0.0)]
    lo_b = [0.0, mu1 - 2 * s1g, 2.0, 0.0, 0.87 * mu1, 2.0, 0.0]
    hi_b = [np.inf, mu1 + 2 * s1g, 0.045 * mu1,
            np.inf, 0.985 * mu1, 0.045 * mu1, np.inf]
    seeds = np.clip(seeds, lo_b, hi_b)
    try:
        p2, _ = curve_fit(_gauss2, x, y, p0=seeds, bounds=(lo_b, hi_b),
                          maxfev=40000)
        chi2 = float(np.sum((y - _gauss2(x, *p2)) ** 2 / np.maximum(y, 1.0)))
    except RuntimeError:
        p2, chi2 = None, np.inf

    info = {"search_mv": list(search_mv), "chi2_one": round(chi1, 1),
            "chi2_two": round(chi2, 1) if np.isfinite(chi2) else None}
    if p2 is not None and chi2 < 0.8 * chi1:
        a1, m1, s1, a2, m2, s2, _ = p2
        s1, s2 = abs(s1), abs(s2)
        n1, n2 = abs(a1) * s1, abs(a2) * s2
        sep = abs(m1 - m2) / max(m1, m2)
        w1 = n1 / (n1 + n2)
        if sep > 0.02 and 0.05 < w1 < 0.95:
            states = [GainState(m / alpha_peak_mev, w, s / m) for m, w, s in
                      ((m1, w1, s1), (m2, 1 - w1, s2))]
            states.sort(key=lambda st: -st.gain_mv_per_mev)
            info["model"] = "two-gaussian"
            return states, info
    a, mu, s, _ = p1
    info["model"] = "one-gaussian"
    return [GainState(abs(mu) / alpha_peak_mev, 1.0, abs(s) / abs(mu))], info


# ------------------------------------------------------------ forward model

def overlap_rebin(src_edges: np.ndarray, dst_edges: np.ndarray) -> np.ndarray:
    """T (ndst, nsrc): fraction of each source bin inside each target bin."""
    lo = np.maximum(dst_edges[:-1, None], src_edges[None, :-1])
    hi = np.minimum(dst_edges[1:, None], src_edges[None, 1:])
    width = np.diff(src_edges)[None, :]
    return np.clip(hi - lo, 0.0, None) / width


def merge_columns(n: int, k: int) -> np.ndarray:
    """G (n, n//k): merges k equal-width incident bins (flat within merge)."""
    if n % k:
        raise ValueError(f"{n} incident bins not divisible by rebin {k}")
    G = np.zeros((n, n // k))
    for j in range(n // k):
        G[j * k:(j + 1) * k, j] = 1.0 / k
    return G


@dataclass
class ForwardModel:
    A: np.ndarray                      # (n_mv, n_phi), cm^2
    mv_edges: np.ndarray               # fitted mV bins
    kinds: list[str]
    inc_edges: dict[str, np.ndarray]   # merged incident edges per kind
    slices: dict[str, slice]           # columns of A per kind
    states: list[GainState]


def build_forward(
    matrices: dict[str, ResponseMatrix],
    states: list[GainState],
    mv_edges: np.ndarray,
    inc_rebin: dict[str, int],
) -> ForwardModel:
    blocks, inc_edges, slices, start = [], {}, {}, 0
    for kind, rm in matrices.items():
        if float(rm.dep_edges[-1]) * max(s.gain_mv_per_mev for s in states) \
                < float(mv_edges[0]):
            raise ValueError(
                f"{kind}: all deposits fall below the fitted window "
                f"(trigger); this data cannot constrain the {kind} flux")
        A_kind = 0.0
        for st in states:
            sm = rm.with_resolution(0.0, st.relative_sigma)
            T = overlap_rebin(rm.dep_edges * st.gain_mv_per_mev, mv_edges)
            A_kind = A_kind + st.weight * (T @ sm.matrix)
        k = inc_rebin.get(kind, 1)
        G = merge_columns(A_kind.shape[1], k)
        A_kind = A_kind @ G
        blocks.append(A_kind)
        inc_edges[kind] = rm.inc_edges[::k]
        slices[kind] = slice(start, start + A_kind.shape[1])
        start += A_kind.shape[1]
    return ForwardModel(np.hstack(blocks), mv_edges, list(matrices),
                        inc_edges, slices, states)


# ------------------------------------------------------------------- MLEM

def mlem(
    A: np.ndarray,
    y: np.ndarray,
    max_iter: int = 2000,
    target_chi2_ndof: float = 1.0,
    plateau_rtol: float = 1e-5,
) -> tuple[np.ndarray, dict]:
    sens = A.sum(axis=0)
    live = sens > 0
    phi = np.full(A.shape[1], y.sum() / max(A.sum(), 1e-300))
    phi[~live] = 0.0
    chi_hist, it = [], 0
    for it in range(1, max_iter + 1):
        yhat = A @ phi
        np.clip(yhat, 1e-300, None, out=yhat)
        phi[live] *= (A.T @ (y / yhat))[live] / sens[live]
        chi = float(np.sum((y - yhat) ** 2 / np.maximum(yhat, 1e-12)))
        chi_hist.append(chi)
        if chi / len(y) <= target_chi2_ndof:
            break
        if it > 50 and abs(chi_hist[-21] - chi) < plateau_rtol * chi:
            break
    return phi, {"iterations": it, "chi2": chi_hist[-1],
                 "chi2_ndof": chi_hist[-1] / len(y), "chi2_history": chi_hist}


def bootstrap_errors(
    A: np.ndarray, y: np.ndarray, iterations: int, n_boot: int = 30,
    seed: int = 20261208,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    reps = np.empty((n_boot, A.shape[1]))
    for b in range(n_boot):
        yb = rng.poisson(np.maximum(y, 0.0)).astype(float)
        reps[b], _ = mlem(A, yb, max_iter=iterations,
                          target_chi2_ndof=0.0, plateau_rtol=0.0)
    return reps.std(axis=0)


# -------------------------------------------------------------- top level

@dataclass
class UnfoldResult:
    run: H5Channel
    model: ForwardModel
    y: np.ndarray
    phi: np.ndarray
    phi_err: np.ndarray
    info: dict
    extras: dict = field(default_factory=dict)

    def fluence(self, kind: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(edges_mev, fluence_cm2 per bin, err) over the whole run."""
        s = self.model.slices[kind]
        return self.model.inc_edges[kind], self.phi[s], self.phi_err[s]

    def band(self, kind: str, lo: float, hi: float) -> tuple[float, float]:
        edges, phi, err = self.fluence(kind)
        c = 0.5 * (edges[:-1] + edges[1:])
        m = (c >= lo) & (c < hi)
        return float(phi[m].sum()), float(np.sqrt((err[m] ** 2).sum()))


def rebin_measured(run: H5Channel, mv_lo: float, mv_hi: float,
                   factor: int = 16) -> tuple[np.ndarray, np.ndarray]:
    """Group `factor` ADC bins; keep whole groups inside [mv_lo, mv_hi]."""
    edges = run.edges_mv
    n = (len(edges) - 1) // factor * factor
    ge = edges[:n + 1:factor]
    gc = np.add.reduceat(run.counts[:n], np.arange(0, n, factor))
    keep = (ge[:-1] >= mv_lo) & (ge[1:] <= mv_hi)
    first, last = np.argmax(keep), len(keep) - np.argmax(keep[::-1])
    return ge[first:last + 1], gc[first:last]


def unfold_channel(
    h5_path: str | Path,
    channel: str,
    matrices: dict[str, ResponseMatrix],
    search_mv: tuple[float, float] | None = None,
    states: list[GainState] | None = None,
    inc_rebin: dict[str, int] | None = None,
    dep_max_mev: float = 9.2,
    fit_lo_mv: float | None = None,
    rebin_factor: int = 16,
    max_iter: int = 2000,
    n_boot: int = 30,
) -> UnfoldResult:
    run = load_h5_channel(h5_path, channel)
    if "xray" in matrices:
        rm = matrices["xray"]
        raise ValueError(
            "xray matrix: deposits reach only "
            f"{rm.dep_edges[-1] * 1e3:.0f} keV x gain ~ a few mV, below the "
            f"{run.trigger_mv:.0f} mV trigger; this run cannot constrain the "
            "X-ray flux - drop it from --matrix")

    if states is None:
        if search_mv is None:
            # the operators set the DAQ ROI around the DT alpha peak; search
            # a slightly inflated ROI window, else around the nominal gain
            if np.isfinite(run.roi_mv).all() and run.roi_mv[1] > 0:
                search_mv = (0.88 * run.roi_mv[0], 1.18 * run.roi_mv[1])
            else:
                search_mv = (0.80 * ALPHA_PEAK_MEV * 100.0,
                             1.45 * ALPHA_PEAK_MEV * 100.0)
        states, state_info = fit_states(run, search_mv)
    else:
        state_info = {"model": "given"}

    gains = [s.gain_mv_per_mev for s in states]
    lo = fit_lo_mv if fit_lo_mv is not None else run.trigger_mv + 5.0
    hi = dep_max_mev * max(gains)
    mv_edges, y = rebin_measured(run, lo, min(hi, run.range_mv), rebin_factor)

    model = build_forward(matrices, states, mv_edges,
                          inc_rebin or {"neutron": 4, "gamma": 4})
    phi, info = mlem(model.A, y, max_iter=max_iter)
    phi_err = bootstrap_errors(model.A, y, info["iterations"], n_boot)
    info = {k: v for k, v in info.items() if k != "chi2_history"}
    info["states"] = state_info
    info["fit_window_mv"] = [float(mv_edges[0]), float(mv_edges[-1])]
    info["counts_fitted"] = float(y.sum())
    info["counts_above_window"] = float(
        run.counts[run.amplitude_mv > mv_edges[-1]].sum())
    info["counts_total"] = float(run.counts.sum())
    return UnfoldResult(run, model, y, phi, phi_err, info)


# ------------------------------------------------------------- reporting

def roi_efficiency_dt(
    res: UnfoldResult, dt_window_mev: tuple[float, float] = (13.0, 15.5),
) -> float:
    """cm^2 per DT neutron for the channel's ROI, using the unfolded DT shape."""
    m = res.model
    roi_w = np.clip(
        np.minimum(m.mv_edges[1:], res.run.roi_mv[1])
        - np.maximum(m.mv_edges[:-1], res.run.roi_mv[0]), 0.0, None,
    ) / np.diff(m.mv_edges)
    edges, phi, _ = res.fluence("neutron")
    c = 0.5 * (edges[:-1] + edges[1:])
    shape = np.where((c >= dt_window_mev[0]) & (c < dt_window_mev[1]), phi, 0.0)
    if shape.sum() <= 0:
        return float("nan")
    cols = m.A[:, m.slices["neutron"]]
    return float(roi_w @ cols @ (shape / shape.sum()))


def write_outputs(res: UnfoldResult, out_dir: str | Path,
                  dt_window_mev: tuple[float, float] = (13.0, 15.5)) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    run, m = res.run, res.model
    T = run.duration_s

    arrays = {
        "mv_edges": m.mv_edges, "counts": res.y, "refit": m.A @ res.phi,
        "state_gains": np.array([s.gain_mv_per_mev for s in m.states]),
        "state_weights": np.array([s.weight for s in m.states]),
        "state_rel_sigma": np.array([s.relative_sigma for s in m.states]),
    }
    summary = {
        "run": run.name, "channel": run.channel, "duration_s": T,
        "trigger_mv": run.trigger_mv, "roi_mv": list(run.roi_mv),
        "notes": " ".join(run.notes.split()),
        "states": [vars(s) for s in m.states],
        "mlem": res.info, "kinds": {},
    }
    for kind in m.kinds:
        edges, phi, err = res.fluence(kind)
        arrays[f"{kind}_inc_edges"] = edges
        arrays[f"{kind}_fluence_cm2"] = phi
        arrays[f"{kind}_fluence_err_cm2"] = err
        # sensitivity: counts per unit fluence per bin; bins far below the
        # trigger (gammas < ~0.8 MeV here) are unconstrained, not empty
        sens = m.A[:, m.slices[kind]].sum(axis=0)
        arrays[f"{kind}_sensitivity_cm2"] = sens
        constrained = sens > 0.05 * sens.max()
        arrays[f"{kind}_constrained"] = constrained
        first = int(np.argmax(constrained))
        tot, tot_e = res.band(kind, edges[0], edges[-1])
        con, con_e = res.band(kind, float(edges[first]), float(edges[-1]))
        summary["kinds"][kind] = {
            "fluence_total_cm2": tot, "fluence_total_err_cm2": tot_e,
            "flux_mean_cm2_s": tot / T, "flux_mean_err_cm2_s": tot_e / T,
            "constrained_above_mev": float(edges[first]),
            "flux_constrained_cm2_s": con / T,
            "flux_constrained_err_cm2_s": con_e / T,
        }
    if "neutron" in m.kinds:
        for label, lo, hi in (("dt", *dt_window_mev), ("dd", 2.0, 3.0)):
            fl, fe = res.band("neutron", lo, hi)
            summary["kinds"]["neutron"][f"{label}_band_mev"] = [lo, hi]
            summary["kinds"]["neutron"][f"{label}_fluence_cm2"] = fl
            summary["kinds"]["neutron"][f"{label}_fluence_err_cm2"] = fe
            summary["kinds"]["neutron"][f"{label}_flux_mean_cm2_s"] = fl / T
        eff_roi = roi_efficiency_dt(res, dt_window_mev)
        summary["roi_efficiency_dt_cm2"] = eff_roi
        if np.isfinite(eff_roi) and eff_roi > 0:
            k = np.ones(60) / 60.0  # 1-minute boxcar on the 1 Hz trace
            roi_smooth = np.convolve(run.rate_roi, k, "valid")
            t_smooth = np.convolve(run.rate_time_s, k, "valid")
            arrays["dt_flux_time_s"] = t_smooth
            arrays["dt_flux_cm2_s"] = roi_smooth / eff_roi
            summary["dt_flux_peak_cm2_s"] = float(arrays["dt_flux_cm2_s"].max())
    summary["caveats"] = [
        "channels a and b are both B7 diamonds (owner-confirmed, Dec 2026);"
        " matrices use the placeholder housing geometry pending the datasheet",
        "x-ray (<=120 keV) deposits lie below the trigger: not constrained",
        "gamma matrix covers 0.1-3 MeV; higher-energy capture gammas are"
        " folded into the neutron/gamma bins that mimic them",
        f"{res.info['counts_above_window']:.0f} counts above the fit window"
        " (discharge pickup / pileup) are excluded",
        "fluence errors are Poisson bootstrap only; response-matrix and"
        " gain-state systematics are separate",
    ]
    np.savez_compressed(out_dir / "unfold.npz", **arrays)
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    _plot_unfold(res, out_dir, summary)
    return summary


def _plot_unfold(res: UnfoldResult, out_dir: Path, summary: dict) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "serif", "axes.grid": True})
    run, m = res.run, res.model
    centers = 0.5 * (m.mv_edges[:-1] + m.mv_edges[1:])

    fig, (ax, axr) = plt.subplots(
        2, 1, figsize=(9, 7), sharex=True,
        gridspec_kw={"height_ratios": [3, 1]})
    yhat = m.A @ res.phi
    ax.semilogy(centers, res.y, drawstyle="steps-mid", lw=0.8, label="measured")
    ax.semilogy(centers, yhat, drawstyle="steps-mid", lw=0.8, label="refit")
    for mv, ls in ((run.roi_mv[0], ":"), (run.roi_mv[1], ":")):
        ax.axvline(mv, color="grey", ls=ls, lw=0.8)
    ax.set_ylabel("counts / bin")
    ax.legend(title=f"{run.name} ch {run.channel} "
                    f"(chi2/ndof {res.info['chi2_ndof']:.2f})")
    with np.errstate(divide="ignore", invalid="ignore"):
        pull = (res.y - yhat) / np.sqrt(np.maximum(yhat, 1.0))
    axr.plot(centers, pull, lw=0.6)
    axr.axhline(0, color="k", lw=0.6)
    axr.set_ylim(-6, 6)
    axr.set_xlabel("recorded amplitude [mV]")
    axr.set_ylabel("pull")
    fig.tight_layout()
    fig.savefig(out_dir / "refit.png", dpi=150)
    plt.close(fig)

    z = np.load(out_dir / "unfold.npz")
    fig, axes = plt.subplots(2, len(m.kinds),
                             figsize=(6.5 * len(m.kinds), 7.5), squeeze=False)
    for col, kind in enumerate(m.kinds):
        edges, phi, err = res.fluence(kind)
        w = np.diff(edges)
        c = 0.5 * (edges[:-1] + edges[1:])
        rate, rerr = phi / w / run.duration_s, err / w / run.duration_s
        con = z[f"{kind}_constrained"]
        lo_mev = summary["kinds"][kind]["constrained_above_mev"]

        ax = axes[0][col]
        ax.plot(c, rate, drawstyle="steps-mid", lw=0.9)
        ax.fill_between(c, np.maximum(rate - rerr, 0.0), rate + rerr,
                        step="mid", alpha=0.3)
        if lo_mev > edges[0]:
            ax.axvspan(edges[0], lo_mev, color="grey", alpha=0.25)
        ax.set_ylabel(r"flux [cm$^{-2}$ s$^{-1}$ MeV$^{-1}$]")
        ax.set_title(
            f"{kind}: "
            f"{summary['kinds'][kind]['flux_constrained_cm2_s']:.3e}"
            r" cm$^{-2}$ s$^{-1}$" + f" above {lo_mev:.2f} MeV")

        # coarse rebin (x5): errors added in quadrature (MLEM neighbours
        # anti-correlate, so this is conservative)
        k = 5 if len(c) % 5 == 0 else 4 if len(c) % 4 == 0 else 1
        ce = edges[::k]
        cp = phi.reshape(-1, k).sum(axis=1)
        cerr = np.sqrt((err.reshape(-1, k) ** 2).sum(axis=1))
        cw = np.diff(ce)
        ax = axes[1][col]
        ax.errorbar(0.5 * (ce[:-1] + ce[1:]), cp / cw / run.duration_s,
                    yerr=cerr / cw / run.duration_s, xerr=0.5 * cw,
                    fmt=".", ms=3, lw=0.8)
        ax.set_yscale("log")
        if lo_mev > edges[0]:
            ax.axvspan(edges[0], lo_mev, color="grey", alpha=0.25)
        ax.set_xlabel(f"incident {kind} energy [MeV]")
        ax.set_ylabel(r"flux [cm$^{-2}$ s$^{-1}$ MeV$^{-1}$]")
    fig.suptitle(f"{run.name} ch {run.channel} - grey: below trigger, "
                 "unconstrained", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_dir / "flux.png", dpi=150)
    plt.close(fig)

    if "dt_flux_time_s" in np.load(out_dir / "unfold.npz"):
        z = np.load(out_dir / "unfold.npz")
        fig, ax = plt.subplots(figsize=(10, 4))
        ax.plot(z["dt_flux_time_s"] / 3600.0, z["dt_flux_cm2_s"], lw=0.7)
        ax.set_xlabel("time [h]")
        ax.set_ylabel(r"DT flux [cm$^{-2}$ s$^{-1}$]")
        ax.set_title(f"{run.name} ch {run.channel}: DT flux from ROI rate "
                     f"(eff {summary['roi_efficiency_dt_cm2']:.3e} cm$^2$)")
        fig.tight_layout()
        fig.savefig(out_dir / "dt_flux_time.png", dpi=150)
        plt.close(fig)
