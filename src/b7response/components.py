"""Component list (config/components/*.yaml) -> pulse-train Components.

Each component has a particle, a spectrum (gaussian | lines | kramers |
tabulated), a geometry (parallel only here; isotropic_from is a field-mode
concept) and a fluence rate. Deposits are sampled from a response matrix
folded with the spectrum; the pulse rate is fluence_rate x folded efficiency.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .matrix import ResponseMatrix
from .pulsetrain import Component, matrix_sampler

REPO = Path(__file__).resolve().parents[2]


def _al_mu_over_rho(e_mev: np.ndarray) -> np.ndarray:
    """Al mass attenuation (cm^2/g), photoelectric power law + Compton floor
    fitted to the NIST 30-100 keV reference points. Valid ~5-100 keV; below
    that a 1 mm filter is opaque anyway."""
    ref = json.loads(
        (REPO / "data" / "nuclear" / "reference" / "al_photon_attenuation_nist.json")
        .read_text()
    )
    pts = {float(k) / 1e3: v for k, v in ref["mu_over_rho_cm2_g"].items()}
    e = np.array(sorted(pts))
    mu = np.array([pts[k] for k in sorted(pts)])
    a = np.vstack([e**-3, np.ones_like(e)]).T
    c1, c2 = np.linalg.lstsq(a, mu, rcond=None)[0]
    e_mev = np.asarray(e_mev, float)
    return c1 * np.clip(e_mev, 1e-4, None) ** -3 + c2


def spectrum_weights(spec: dict, inc_edges: np.ndarray) -> np.ndarray:
    """Per-incident-bin fluence weights for a spectrum dict (any norm)."""
    lo, hi = inc_edges[:-1], inc_edges[1:]
    centers = 0.5 * (lo + hi)
    kind = spec["kind"]
    if kind == "gaussian":
        from scipy.special import erf

        mean, sigma = spec["mean_mev"], spec["sigma_mev"]
        z_hi = (hi - mean) / (np.sqrt(2) * sigma)
        z_lo = (lo - mean) / (np.sqrt(2) * sigma)
        return 0.5 * (erf(z_hi) - erf(z_lo))
    if kind == "lines":
        w = np.zeros(len(centers))
        for e, inten in zip(spec["lines_mev"], spec["intensities"]):
            if lo[0] <= e < hi[-1]:
                w[np.searchsorted(inc_edges, e, side="right") - 1] += inten
        return w
    if kind == "kramers":
        e0 = spec["endpoint_kev"] / 1e3
        w = np.clip(e0 - centers, 0.0, None) / np.clip(centers, 1e-6, None)
        filt = spec.get("filter")
        if filt:
            if filt["material"] not in ("G4_Al", "Al", "aluminium", "aluminum"):
                raise ValueError("kramers filter supports aluminium only")
            rho_t = 2.699 * filt["thickness_mm"] / 10.0
            w = w * np.exp(-_al_mu_over_rho(centers) * rho_t)
        return w * (hi - lo)
    if kind == "tabulated":
        tab = np.loadtxt(spec["file"], delimiter=",")
        val = np.interp(centers, tab[:, 0], tab[:, 1], left=0.0, right=0.0)
        return val * (hi - lo)
    raise ValueError(f"unknown spectrum kind {kind!r}")


def pick_matrix(component: dict, matrices: dict[str, ResponseMatrix]) -> ResponseMatrix:
    """Choose the matrix for a component: explicit key, else particle (+ energy
    range for photons: <= 100 keV -> xray, else gamma)."""
    if "matrix" in component:
        return matrices[component["matrix"]]
    particle = component["particle"]
    if particle == "neutron":
        return matrices["neutron"]
    spec = component["spectrum"]
    top_mev = {
        "gaussian": lambda s: s["mean_mev"] + 3 * s["sigma_mev"],
        "lines": lambda s: max(s["lines_mev"]),
        "kramers": lambda s: s["endpoint_kev"] / 1e3,
        "tabulated": lambda s: np.loadtxt(s["file"], delimiter=",")[:, 0].max(),
    }[spec["kind"]](spec)
    return matrices["xray" if top_mev <= 0.1 else "gamma"]


def build_components(
    cfg: dict, matrices: dict[str, ResponseMatrix]
) -> tuple[list[Component], dict]:
    """Returns (components, info). info maps name -> {rate_hz, efficiency_cm2}."""
    comps, info = [], {}
    for c in cfg["components"]:
        rm = pick_matrix(c, matrices)
        w = spectrum_weights(c["spectrum"], rm.inc_edges)
        sampler, eff = matrix_sampler(rm, w)
        if "rate_hz" in c:
            rate = float(c["rate_hz"])
        else:
            rate = float(c["fluence_rate_cm2_s"]) * eff
        comps.append(Component(c["name"], rate, sampler))
        info[c["name"]] = {"rate_hz": rate, "efficiency_cm2": eff,
                           "placeholder": bool(c.get("placeholder", False))}
    return comps, info
