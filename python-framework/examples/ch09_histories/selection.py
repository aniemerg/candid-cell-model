"""Select the participant before choosing its outcome."""

from cellmodel import Chance, uniform

OUTCOMES = {"first": ("first, outcome a", "first, outcome b"), "second": ("second, only outcome",)}

candidate_then_outcome: Chance[str] = uniform(OUTCOMES).then(lambda c: uniform(OUTCOMES[c]))

# The error. Sampling the three descriptions uniformly favors the first candidate.
descriptions_uniformly: Chance[str] = uniform(o for listed in OUTCOMES.values() for o in listed)
