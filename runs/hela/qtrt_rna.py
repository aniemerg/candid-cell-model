"""Optional nuclear transit from QTRT transcription to usable cytosolic RNA.

Each state is in copies per living cell. Fluxes are copies per living cell
per hour. The caller replaces the corresponding direct RNA arrivals with
the transit exits and applies transcription controls to new recruitment.
"""

from dataclasses import dataclass
from functools import cached_property
import math

import numpy as np


GENES = ("QTRT1", "QTRT2")

# Boundless f714613a2f4d08c0774b0870f6f908d2ee0d08c2, runs/transcript_parameters.py
# LOCI rows 929–930. RefSeq Select hg38 spans (including introns) and terminal
# windows in nt. Both have 10 exons. HeLa's transcript evidence is gene-level.
SPAN_NT = (11927, 31686)  # NM_031209.3, NM_024638.4
TERMINAL_NT = (0, 2750)

# Boundless runs/transcript_production.py locus uses 1/T for pause release,
# occupied processing and paired export passage, and 1/(U T) for the U2 and
# NXF1-NXT1 encounters. Transfer at assumed 10 min/T, with the pause gate and
# channel factor fixed at unity and free U2 and receptor at one reference U.
# Boundless starts with 1 U free U2 (runs/contributions/l04_u2af.py:86), 0 U
# assembled channel (runs/contributions/l08_nup62.py:46), and 0 U paired
# receptor (runs/contributions/l04_nxf1.py:94). The passage law already has
# a baseline channel factor of one. Buffering the receptor at one reference
# U supplies assumed steady HeLa capacity. Machinery occupancy, nucleotide
# costs and RNA turnover beyond growth dilution are outside this timing model.
PROCESSING_H = 6.0


@dataclass(frozen=True)
class QtrtRNAFlux:
    dstate_copies_h: np.ndarray  # (gene, stage)
    recruited_copies_h: np.ndarray
    dilution_copies_h: np.ndarray  # summed over stages for each gene
    arrival_copies_h: np.ndarray


@dataclass(frozen=True)
class QtrtRNA:
    """One elongation wait alone, or the processed Boundless pathway."""

    mode: str = "processed"
    # Borrow the human BruDRB-seq median from Veloso et al., PMID 24714810,
    # following Boundless. This is a sensitivity parameter in kb/min.
    velocity_kb_min: float = 1.5
    # The shared growth program can request less RNA at inoculation
    # than the unrestricted 24.67 h reference. 'regulated' initializes
    # the pathway for the common unperturbed preparation. 'reference'
    # retains the initial, unregulated comparison as a sensitivity.
    start: str = "regulated"
    # Vary the common assumed 1/T rates without changing the independently
    # sourced elongation speed. At 10 min/T the five waits each use 6/h.
    processing_h: float = PROCESSING_H

    def __post_init__(self):
        if self.mode not in ("processed", "span"):
            raise ValueError("QTRT RNA transit mode must be 'processed' or 'span'")
        if not math.isfinite(self.velocity_kb_min) or self.velocity_kb_min <= 0.0:
            raise ValueError("QTRT RNA elongation requires a finite positive speed in kb/min")
        if self.start not in ("regulated", "reference"):
            raise ValueError("Use regulated or reference pre-dose QTRT RNA supply")
        if not math.isfinite(self.processing_h) or self.processing_h <= 0:
            raise ValueError("QTRT RNA processing needs a finite positive rate per hour")
        if self.mode == "span" and self.processing_h != PROCESSING_H:
            raise ValueError("A span-only delay has no processing waits")

    @property
    def stages(self) -> tuple[str, ...]:
        if self.mode == "span":
            return ("elongating",)
        return ("paused", "elongating", "precursor", "u2_bound", "mature", "export_bound")

    @property
    def shape(self) -> tuple[int, int]:
        return len(GENES), len(self.stages)

    @cached_property
    def rates_h(self) -> np.ndarray:
        """Stage transition hazards in h⁻¹, in (gene, stage) order."""
        elongation = self.velocity_kb_min * 60_000.0 / np.asarray(SPAN_NT)
        rates = np.full(self.shape, self.processing_h, dtype=float)
        rates[:, self.stages.index("elongating")] = elongation
        rates.setflags(write=False)
        return rates

    @cached_property
    def early_probability(self) -> np.ndarray:
        """Elongation exits routed straight to mature nuclear RNA."""
        if self.mode == "span":
            probability = np.zeros(len(GENES))
        else:
            terminal_h = np.asarray(TERMINAL_NT) / (self.velocity_kb_min * 60_000.0)
            # Boundless locus uses U2/(U2+reference) = 1/2 at one free U2.
            probability = -0.5 * np.expm1(-self.processing_h * terminal_h)
        probability.setflags(write=False)
        return probability

    def arrival(self, state: np.ndarray) -> np.ndarray:
        """Current cytosolic RNA arrival rate from the final transit state."""
        return np.maximum(state[:, -1], 0.0) * self.rates_h[:, -1]

    def _balanced(self, arrival_copies_h, growth_h):
        # Stage survival is forward hazard divided by total exit hazard.
        # Multiply path survival through the pause and span, then merge the
        # early and fully processed branches before receptor binding.
        exits = self.rates_h + growth_h
        feeds = np.ones(self.shape)
        if self.mode == "processed":
            pause, elongation, encounter, resolve, bind, _ = (self.rates_h / exits).T
            completed = pause * elongation
            pending = (1.0 - self.early_probability) * completed
            processing = pending * encounter
            mature = self.early_probability * completed + processing * resolve
            feeds.T[1:] = (pause, pending, processing, mature, mature * bind)
        per_entry = feeds / exits
        entry = arrival_copies_h / self.arrival(per_entry)
        return per_entry, entry

    def initial(self, arrival_copies_h: np.ndarray, growth_h: float) -> np.ndarray:
        """Stationary stage occupancy for the desired HeLa arrivals and dilution."""
        per_entry, entry = self._balanced(arrival_copies_h, growth_h)
        return per_entry * entry[:, None]

    def flux(
        self,
        state: np.ndarray,
        requested_arrival_copies_h: np.ndarray,
        growth_h: float,
    ) -> QtrtRNAFlux:
        """Route current RNA and normalize new entry for the supplied growth.

        Gross recruitment compensates for predicted stationary transit
        dilution. A change in recruitment affects departures only after
        the new RNA has traversed the pathway. The signed state still
        determines dilution and conservation if a solver undershoots zero.
        """
        _, entry = self._balanced(requested_arrival_copies_h, growth_h)
        departure = self.rates_h * np.maximum(state, 0.0)
        dilution = growth_h * state
        derivative = -departure - dilution
        derivative[:, 0] += entry
        derivative[:, 1:] += departure[:, :-1]
        if self.mode == "processed":
            early = departure[:, 1] * self.early_probability
            derivative[:, 2] -= early
            derivative[:, 4] += early
        return QtrtRNAFlux(derivative, entry, dilution.sum(axis=1), departure[:, -1])
