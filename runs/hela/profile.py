"""Load a compact, replaceable HeLa tRNA calibration."""

from dataclasses import dataclass, replace
import math
import json
from pathlib import Path

from .queuine import Pulse

PARAMETERS = Path(__file__).with_name("trna.json")


@dataclass(frozen=True)
class Profile:
    pulse: Pulse
    glyco_h: tuple[float, float]
    carrier_fraction: float
    name: str
    starts: dict[int, tuple[float, ...]]


def load_profile(path=PARAMETERS):
    data = json.loads(path.read_text())
    return Profile(
        Pulse(**data["pulse"]),
        tuple(data["glyco_turnover_h_inv"]),
        data["assumed_surface_fraction"],
        data["model"],
        {int(k): tuple(v) for k, v in data["initial_fractions"].items()},
    )


def scaled_profile(scale=1.0, profile=None):
    """Joint scale of four tRNA pools and effective catalytic turnovers.

    This links uncertain quantities in a sensitivity analysis. No extra
    TGT complexes or change in affinities. At 1.75, the effective exchange
    kcat is 27.80 h^-1, below the isolated human Tyr reference 29.52 h^-1
    in doi:10.1093/nar/gkq1188. See the source and capacity table in
    calibration/hela. Entry capacity is set separately.
    """
    p = profile or load_profile()
    if not math.isfinite(scale) or scale <= 0.0:
        raise ValueError("A positive finite tRNA scale is required")
    if scale == 1.0:
        return p
    pulse = replace(
        p.pulse, pools=tuple(scale * x for x in p.pulse.pools), kcat_h=p.pulse.kcat_h * scale
    )
    return replace(p, pulse=pulse, glyco_h=tuple(scale * x for x in p.glyco_h))
