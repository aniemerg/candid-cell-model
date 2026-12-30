"""Post-termination and conditional stalled-ribosome recovery.

Amounts and flows count ribosome copies and copies/h per living cell.
The translation program owns chain production and the total particle
pool. This module partitions that pool into post-stop, post-split and
optional stalled cohorts. Subunits awaiting small-subunit recovery
reserve one whole particle-equivalent until both are reusable.

Donors l06_erf3, l06_abce1 and l06_denr support eRF3-dependent
termination, ABCE1 splitting and DENR:MCTS1 or EIF2D small-subunit
recovery. The donor l06_pelo supplies the PELO/HBS1L-1 rescue
alternative. One GTP per ordinary termination or PELO recognition,
and one effective ATP per ABCE1 split, follow those donors. The
additional GTP is distinct from the two per elongation residue and
the initiation charge. ABCE1's two nucleotide sites are represented
by one effective hydrolysis, as in l06_abce1. Factor chains return
after each service. Protein maturation, Fe-S loading and untracked
quality control are assumed permissive.

Ciandrini et al., https://pmc.ncbi.nlm.nih.gov/articles/PMC4233708/,
used 0.8/s effective recycling in a yeast model, estimated from Rli1p
abundance. We borrow this as the post-stop splitting hazard, not a
measured HeLa ABCE1 kcat. Its mean ungated residence is 1.25 s.
Shoemaker and Green, https://pmc.ncbi.nlm.nih.gov/articles/PMC3251084/,
reconstituted coupled yeast release and splitting. A yeast proteome
model (https://research.vu.nl/ws/files/215266181/
grigaitisthesis20230125%20-%2063d26f94e42b9.pdf) uses 0.15/s for
eRF-mediated termination based on that work. We use this as a service
scale, not an independently measured HeLa enzyme turnover.

Small-subunit clearance is assumed 0.5/s, a 2 s residence, since the
in-vitro DENR/MCTS1 and EIF2D routes do not establish a comparable
whole-cell rate. Yeast Dom34/Hbs1/Rli1 rescue was about 1.6/min for
elongating complexes (https://pmc.ncbi.nlm.nih.gov/articles/PMC3989619/).
We use this as the conditional stall-recognition hazard and service
scale. These transfers are uncertain and replaceable. Ordinary factor
service is given at least 25% reference headroom when the borrowed
scale cannot sustain reference demand. This calibrates effective service,
and does not establish faster molecular catalysis. No stall incidence is
inferred from completed chains. Optional stalled input must be
removed from the translating cohort without crediting a completed
protein. Released RNA, tRNA and nascent chains remain with the
caller or outside this conditional boundary.
"""

from dataclasses import dataclass

import numpy as np

from .energetics import MOLECULES_PER_FMOL


GENES = (
    ("ETF1", "P62495"), ("GSPT1", "P15170"), ("GSPT2", "Q8IYD1"),
    ("ABCE1", "P61221"), ("DENR", "O43583"), ("MCTS1", "Q9ULC4"),
    ("EIF2D", "P41214"), ("PELO", "Q9BRX2"), ("HBS1L", "Q9Y450"),
)
STAGES = ("post_termination_copies", "post_split_small_copies",
          "stalled_80s_copies", "pelo_recognized_copies")


@dataclass(frozen=True)
class RecyclingFlux:
    dstate_h: np.ndarray
    atp_to_adp_fmol_h: float
    gtp_to_gdp_fmol_h: float
    readouts: dict


class RibosomeRecycling:
    stages = STAGES

    def __init__(self, reference_u, copies_per_u, reference_complete_copies_h, *,
                 reference_growth_h, ribosome_loss_h=0., reference_atp_mM=2.,
                 reference_gtp_mM=.5):
        self.copies_per_u = copies_per_u
        self.loss_h = ribosome_loss_h
        # First-order hazards in h^-1. Split borrows the effective yeast
        # recycling rate, while small-subunit clearance is an assumption.
        self.split_h = .8 * 3600.
        self.small_h = .5 * 3600.
        self.recognition_h = 1.6 * 60.
        self.atp_half_mM = .1
        self.gtp_half_mM = .05
        self.reference_complete = reference_complete_copies_h
        self.reference_growth = reference_growth_h
        ref = {g: max(0., reference_u[g]) * copies_per_u for g, _ in GENES}
        # One site per eRF1/eRF3 pair and per ABCE1. DENR:MCTS1
        # and EIF2D provide alternative small-subunit recovery sites.
        capacities = (
            min(ref["ETF1"], ref["GSPT1"] + ref["GSPT2"]),
            ref["ABCE1"],
            min(ref["DENR"], ref["MCTS1"]) + ref["EIF2D"],
            min(ref["PELO"], ref["HBS1L"]),
        )
        if min(capacities) <= 0.:
            raise ValueError("Positive reference recycling machinery required")
        atp_gate = self._sat(reference_atp_mM, self.atp_half_mM)
        gtp_gate = self._sat(reference_gtp_mM, self.gtp_half_mM)
        if atp_gate <= 0. or gtp_gate <= 0.:
            raise ValueError("Positive reference ATP and GTP required")
        borrowed = (.15 * 3600., self.split_h, self.small_h)
        gates = (gtp_gate, atp_gate, 1.)
        self.turnover = tuple(max(rate, 1.25 * reference_complete_copies_h / (v * gate))
                              for rate, v, gate in zip(borrowed, capacities[:3], gates)) + (self.recognition_h,)
        k = self.split_h * atp_gate
        post = reference_complete_copies_h / (k + reference_growth_h + self.loss_h)
        small = k * post / (self.small_h + reference_growth_h + self.loss_h)
        self._initial = np.array([post, small, 0., 0.])

    @staticmethod
    def _sat(x, half):
        x = max(0., float(x))
        return x / (half + x)

    def initial(self):
        return self._initial.copy()

    def sequestered_copies(self, state):
        return float(np.maximum(0., np.asarray(state)).sum())

    def _sites(self, active_u):
        return {g: max(0., float(active_u[g])) * self.copies_per_u for g, _ in GENES}

    def termination_scale(self, requested_copies_h, *, active_u, gtp_mM):
        """Apply before treating a ready-to-terminate chain as complete."""
        a = self._sites(active_u)
        capacity = (min(a["ETF1"], a["GSPT1"] + a["GSPT2"])
                    * self.turnover[0] * self._sat(gtp_mM, self.gtp_half_mM))
        request = max(0., float(requested_copies_h))
        return min(1., capacity / request) if request else 1.

    def flux(self, state, *, complete_copies_h, active_u, atp_mM, gtp_mM,
             growth_h, stalled_input_copies_h=0.):
        """Move actual completions into recycling, with optional diverted stalls.

        Call termination_scale on the upstream request before completing
        chains. Stalled input is a separate, already diverted population.
        No GTP is charged for a stall until PELO recognition succeeds.
        """
        post, small, stalled, recognized = np.maximum(0., np.asarray(state))
        a = self._sites(active_u)
        atp = self._sat(atp_mM, self.atp_half_mM)
        gtp = self._sat(gtp_mM, self.gtp_half_mM)
        # HBS1L leaves after hydrolysis. PELO remains on the recognized
        # particle until splitting, and is unavailable to another stall.
        pelo_free = max(0., a["PELO"] - recognized)
        recognition = min(self.recognition_h * stalled,
                          min(pelo_free, a["HBS1L"]) * self.turnover[3]) * gtp
        split_normal = self.split_h * post
        split_stall = self.split_h * recognized
        offered = split_normal + split_stall
        ceiling = a["ABCE1"] * self.turnover[1]
        scale = min(1., ceiling / offered) if offered else 1.
        split_normal *= scale * atp
        split_stall *= scale * atp
        small_sites = min(a["DENR"], a["MCTS1"]) + a["EIF2D"]
        recovered = min(self.small_h * small, small_sites * self.turnover[2])
        completed = max(0., float(complete_copies_h))
        diverted = max(0., float(stalled_input_copies_h))
        loss = self.loss_h + growth_h
        derivative = np.array([
            completed - split_normal - loss * post,
            split_normal + split_stall - recovered - loss * small,
            diverted - recognition - loss * stalled,
            recognition - split_stall - loss * recognized,
        ])
        atp_used = (split_normal + split_stall) / MOLECULES_PER_FMOL
        gtp_used = (completed + recognition) / MOLECULES_PER_FMOL
        return RecyclingFlux(derivative, atp_used, gtp_used, {
            "recycling_post_termination_copies": post,
            "recycling_post_split_small_copies": small,
            "recycling_stalled_copies": stalled,
            "recycling_pelo_recognized_copies": recognized,
            "recycling_split_copies_h": split_normal + split_stall,
            "recycling_recovered_copies_h": recovered,
            "recycling_recognized_copies_h": recognition,
            "recycling_effective_erf_service_h": self.turnover[0],
            "recycling_effective_abce1_service_h": self.turnover[1],
            "recycling_effective_small_service_h": self.turnover[2],
            "recycling_termination_overflow_copies_h": completed * (
                1. - self.termination_scale(completed, active_u=active_u, gtp_mM=gtp_mM)),
        })
