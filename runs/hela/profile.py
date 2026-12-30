"""Load a compact, replaceable HeLa tRNA calibration."""
from dataclasses import dataclass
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
    return Profile(Pulse(**data["pulse"]), tuple(data["glyco_turnover_h_inv"]),
                   data["assumed_surface_fraction"], data["model"],
                   {int(k): tuple(v) for k, v in data["initial_fractions"].items()})
