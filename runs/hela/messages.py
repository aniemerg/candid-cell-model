"""Shared RNA stocks for the cytosolic translation cohorts.

State m is copies per cell divided by the reference copies of that cohort.
The source BRIC loss is treated as apparent loss under balanced growth, with
one source-growth subtraction in transcripts.template_stock. The reference
synthesis is calibrated to the same stock at the model reference growth.
The absolute transcript scale and accessible fractions remain assumptions.
See calibration/hela/data/messages for evidence and limitations.
"""

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class MessageFlux:
    synthesis_h: np.ndarray
    degradation_h: np.ndarray
    dilution_h: np.ndarray
    dmessage: np.ndarray


class MessageProgram:
    """One RNA owner for all translation cohorts, in program.names order.

    Scalar or cohort-array controls multiply reference transcription and
    intrinsic decay separately. A transcription shift does not change decay.
    Intrinsic-decay shifts leave transcription fixed unless requested.
    """

    def __init__(self, program):
        self.names = tuple(program.names)
        if len(set(self.names)) != len(self.names):
            raise ValueError("Duplicate transcript cohorts")
        self.copies = np.array(program.templates, dtype=float, copy=True)
        self.loss = np.array(program.rna_loss, dtype=float, copy=True)
        self.active_fraction = np.array(program.active, dtype=float, copy=True)
        self.reference_growth = float(program.c.growth)
        self._capacity = np.array(program.capacity, dtype=float, copy=True)
        self._occupied = np.array(program.occupied, dtype=float, copy=True)
        self._vacant = np.array(program.vacant, dtype=float, copy=True)
        self._load = np.array(program.load * program.aim, dtype=float, copy=True)
        self._free = float(program.free)
        if (
            np.any(self.copies <= 0)
            or np.any(self.loss < 0)
            or np.any(self._vacant <= 0)
            or self._free <= 0
        ):
            raise ValueError("Positive reference stocks and free capacity required")
        # Per reference copy per hour, not per current copy. A promoter
        # source does not multiply the current RNA stock.
        self.birth_per_reference_h = self.loss + self.reference_growth
        self.birth_h = self.copies * self.birth_per_reference_h

    def factor(self, name, multiplier):
        """A single-cohort nonnegative control vector."""
        if not math.isfinite(multiplier) or multiplier < 0:
            raise ValueError("Multiplier must be finite and nonnegative")
        result = np.ones(len(self.names))
        result[self.names.index(name)] = multiplier
        return result

    def _factor(self, value):
        x = np.broadcast_to(np.asarray(value, dtype=float), self.copies.shape)
        if not np.all(np.isfinite(x)) or np.any(x < 0):
            raise ValueError("Controls must be finite and nonnegative")
        return x

    def counts(self, message, active_scale=1.0):
        """Total and initiation-accessible templates per cell."""
        m = np.asarray(message, dtype=float)
        total = self.copies * np.maximum(m, 0.0)
        active = self.active_fraction * self._factor(active_scale)
        if np.any(active > 1.0):
            raise ValueError("Accessible fraction exceeds total transcripts")
        return total, total * active

    def flux(self, message, growth, transcription=1.0, decay=1.0):
        """Copies/cell/h and normalized derivative.

        Growth is volume-equivalent balanced cell growth in h^-1. Dilution
        is reported separately and is applied once to the current stock.
        The basal source remains fixed at the reference growth.
        """
        if not math.isfinite(growth) or growth < 0:
            raise ValueError("Growth must be finite and nonnegative")
        return self.rates(message, growth, self._factor(transcription), self._factor(decay))

    def rates(self, message, growth, transcription, decay):
        """As flux, with controls prevalidated for the joint integrator."""
        current = self.copies * np.maximum(message, 0.0)
        synthesis = self.birth_h * transcription
        degradation = self.loss * decay * current
        dilution = growth * current
        return MessageFlux(
            synthesis, degradation, dilution, (synthesis - degradation - dilution) / self.copies
        )

    def initiation(self, message, engaged, free_ribosomes, initiation=1.0, active_scale=1.0):
        """Normalized ribosome starts per hour for the existing translator.

        engaged is the fraction of reference engaged particles. Multiply the
        returned rate by program.occupied for starts/cell/h. The caller owns
        completion, runoff and the single shared free-ribosome pool.
        """
        self.counts(message, active_scale)  # validate accessible fractions
        return self.loading(
            message, engaged, free_ribosomes, self._factor(initiation), active_scale
        )[0]

    def loading(self, message, engaged, free_ribosomes, initiation, active_scale):
        """Return starts and available physical slots for validated controls."""
        space = self._capacity * np.maximum(message, 0.0) * active_scale
        vacant = np.maximum(space - self._occupied * np.maximum(engaged, 0.0), 0.0)
        starts = (
            self._load * initiation * max(0.0, free_ribosomes) / self._free * vacant / self._vacant
        )
        return starts, space

    def step_response(self, hours, growth, transcription=1.0, decay=1.0, initial=1.0):
        """Analytic constant-control RNA response, normalized to reference."""
        if not math.isfinite(hours) or hours < 0 or not math.isfinite(growth) or growth < 0:
            raise ValueError("Time and growth must be finite and nonnegative")
        k = self.loss * self._factor(decay) + growth
        source = self.birth_per_reference_h * self._factor(transcription)
        survival = np.exp(-k * hours)
        integral = np.full_like(k, hours)
        np.divide(-np.expm1(-k * hours), k, out=integral, where=k > 0)
        return np.asarray(initial) * survival + source * integral
