"""Nuclear transcript transit on the HeLa expression clock.

Stocks count RNA copies per living cell. Supply, passage and loss count
copies per living cell per hour. Arrival feeds the existing cytosolic
template balance once. That balance owns cytosolic decay and dilution.

The K562 RNA pilot (PMCID PMC11315470, sc03_flow.py) connects mature
nuclear RNA loss by export to cytosolic RNA gain and subsequent
translation. Retain this topology and its separate recruitment and
export interventions, using HeLa replacement and no K562 fitted rates
or observation scales.
"""

from dataclasses import dataclass

import numpy as np

from runs.transcript_parameters import LOCI
from . import geometry
from .rna_machinery import GENES as MACHINERY_GENES, Machinery


# Accessions whose frozen HeLa abundance and transcript inputs exist.
# NXT1 protein turnover uses the HeLa fallback.
MACHINERY = (("NXF1", "Q9UBU9"), ("NXT1", "Q9UKK6"), ("NUP62", "P37198"))
GENES = (*MACHINERY, ("ACTB", "P60709"), ("ALDH2", "P05091"))

# ACTB and ALDH2 are the older native Transcript loci outside LOCI.
# ACTB MANE Select NM_001101.5 / ENST00000646664.1 spans
# chr7:5527148–5530601 (hg38 inclusive, six exons).
# https://www.ncbi.nlm.nih.gov/nuccore/NM_001101.5
# ALDH2 MANE Select NM_000690.4 / ENST00000261733.7 spans
# chr12:111766933–111817532 (hg38 inclusive, 13 exons).
# https://search.clinicalgenome.org/kb/genes/HGNC%3A404
# https://genome.bio.fsu.edu/cgi-bin/hgGene?db=hg38&hgg_gene=ENST00000261733.7
# Use one lag and residual processing only at the donor's nominal rates.
EXTRA_LOCI = {
    "ACTB": ("NM_001101.5", 3_454, 6, 1812, 1.5, 1, 1, "occupied", 1, "pair", 1, 0),
    "ALDH2": ("NM_000690.4", 50_600, 13, 9561, 1.5, 1, 1, "occupied", 1, "pair", 1, 0),
}

def profile(gene, length=None):
    """Use native, exact RefSeq/GENCODE, then length-conditioned geometry.

    The last layer is an effective transcript for an unresolved cohort,
    including aggregate protein groups. Its length must come from the
    Program for those groups. This same profile supplies nucleotide costs.
    """
    known = EXTRA_LOCI.get(gene) or LOCI.get(gene) or geometry.profiles().get(gene)
    if known is not None:
        return known
    if length is None:
        length = geometry.frozen_gene_lengths().get(gene)
    return geometry.effective_profile(length) if length is not None else None


def profile_layer(gene, row):
    if gene in EXTRA_LOCI or gene in LOCI:
        return "native"
    if row[0].startswith("ENST"):
        return "gencode"
    if row[0].startswith("effective:"):
        return "effective"
    return "refseq"


STAGES = (
    "paused", "early_elongation", "elongating", "precursor",
    "processing", "mature", "export_bound",
)

# runs.transcript_production maps one local T to ten minutes. The occupied
# U2 encounter and the pair encounter use 1/(U T) at a free reference U.
# Treat U2 as buffered. For rapid splicing the reference occupancy is 1/2.
# These effective rates absorb recruitment-complex formation and terminal
# processing and passage waits. Pol II and U2 capacities are buffered.
PER_T_TO_PER_H = 6.0
U2_ENCOUNTER_H = PER_T_TO_PER_H
CAPTURE_H = PER_T_TO_PER_H
PARALLEL_H = 0.25 * PER_T_TO_PER_H
# Replaceable first-order nuclear RNA quality control after elongation.
# The K562 fraction-new fit does not identify nuclear decay. This 0.05/h
# sensitivity assumption represents loss from all completed nuclear RNA
# states. Growth dilution is accounted for separately over all stages.
NUCLEAR_DECAY_H = 0.05


@dataclass(frozen=True)
class NuclearRNAFlux:
    dstate_h: np.ndarray
    arrival_h: np.ndarray
    readouts: dict[str, float]
    recruited_h: np.ndarray
    degraded_h: np.ndarray


class NuclearRNA:
    """Batched native transcription lags with shared HeLa export capacity.

    Construct once per Program. Initialize at the reference condition and
    then carry the flat gene-major transit state through perturbations.
    One NXF1–NXT1 pair can carry one RNA at a time. The active NUP62 copy
    fraction scales both exit routes as a proxy for accessible NPCs.
    """

    stages = STAGES

    def __init__(self, program, *, machinery=False, reference_copies=None):
        indices = []
        profiles = []
        layers = {name: 0 for name in ("native", "refseq", "gencode", "effective")}
        self._machinery = tuple(gene for gene, _ in MACHINERY)
        self.available = all(gene in program.genes for gene in self._machinery)
        if self.available:
            # Bulk cohorts also use shared Pol II, splicing and export.
            # Their unresolved architecture is an effective length-bin
            # profile. QTRT1/2 retain their separate native transit owner.
            for index, gene in enumerate(program.names):
                if gene in ("QTRT1", "QTRT2"):
                    continue
                architecture = profile(gene, program.length[index])
                if architecture is not None:
                    indices.append(index)
                    profiles.append(architecture)
                    layers[profile_layer(gene, architecture)] += 1

        self.indices = np.asarray(indices, dtype=np.intp)
        self.genes = tuple(program.names[index] for index in indices)
        self.refseq = tuple(row[0] for row in profiles)
        self.profile_counts = layers
        self.size = len(indices) * len(self.stages)
        self._shape = (len(indices), len(self.stages))
        self._two_lags = np.array([row[5] == 2 for row in profiles], dtype=bool)
        self._occupied = np.array([row[7] == "occupied" for row in profiles], dtype=bool)
        spliced = np.array([row[2] > 1 for row in profiles], dtype=bool)
        # A row with two Erlang substages retains the same mean span wait.
        self._advance_h = np.array([row[4] * 60_000 * row[5] / row[1] for row in profiles])
        self._pause_h = PER_T_TO_PER_H * np.array([row[6] for row in profiles])
        self._process_h = PER_T_TO_PER_H * np.array([row[8] for row in profiles])
        terminal_h = np.array([row[11] / (row[4] * 60_000) if len(row) > 11 else 0
                               for row in profiles])
        self._early_fraction = -0.5 * spliced * np.expm1(-self._process_h * terminal_h)
        self._precursor_h = np.where(self._occupied, U2_ENCOUNTER_H,
                                     self._process_h * np.where(spliced, 0.5, 1.0))
        self._passage_h = PER_T_TO_PER_H * np.array([row[10] for row in profiles])
        self._parallel_h = PARALLEL_H * np.array([row[9] == "parallel" for row in profiles])
        self._loss_h = np.array([0, 0, 0, NUCLEAR_DECAY_H, NUCLEAR_DECAY_H,
                                 NUCLEAR_DECAY_H, NUCLEAR_DECAY_H])
        self._examples = tuple(
            (self.genes.index(gene), gene) for gene in ("ALDH2", "ASNS", "GALE", "GOT2")
            if gene in self.genes
        )
        self.machinery = None
        self._reference_speed_scale = 1.0
        self._reference_splice_scale = 1.0
        if machinery and not self.available:
            raise ValueError("Nuclear export machinery is required for physical RNA transit")
        if machinery and self.available:
            missing = [g for g, _ in MACHINERY_GENES if g not in program.genes]
            if missing:
                raise ValueError(f"Missing nuclear machinery chains: {missing}")
            copies = {g: float(program.chains[program.genes.index(g)])
                      for g in (*self._machinery, *(g for g, _ in MACHINERY_GENES))}
            if reference_copies is not None:
                copies.update(reference_copies)
            self.machinery = Machinery(copies)
            # All spliced transcripts use the same U2 pool. Early bypass
            # is removed so co-transcriptional processing pays for U2 too.
            self._occupied = spliced
            self._early_fraction = np.zeros(len(profiles))
            self._precursor_h = np.where(spliced, U2_ENCOUNTER_H, self._process_h)
        if self.available:
            nxf1, nxt1, nup62 = (
                copies[gene] if self.machinery is not None
                else program.chains[program.genes.index(gene)] for gene in self._machinery
            )
            self._reference_pairs = float(min(nxf1, nxt1))
            self._reference_nup62 = float(nup62)
            self._capture_per_pair_h = CAPTURE_H / self._reference_pairs

    def _reference_export(self, request_h, loss_h):
        # At balance, loaded RNA either passes or is lost. The parallel
        # route bypasses the pair but debits the same mature RNA stock.
        passage_yield = self._passage_h / (self._passage_h + loss_h)
        mature = request_h / (CAPTURE_H * passage_yield + self._parallel_h)
        loaded = mature * CAPTURE_H / (self._passage_h + loss_h)
        return mature, loaded

    def _upstream_feeds(self, mature, loss_h, growth_h):
        # Work backwards from reference mature RNA to recruitment.
        split = self._early_fraction
        post_transcription = self._precursor_h / (self._precursor_h + loss_h)
        post_transcription *= np.where(
            self._occupied, self._process_h / (self._process_h + loss_h), 1.0,
        )
        mature_input = mature * (CAPTURE_H + self._parallel_h + loss_h)
        elongation_exit = mature_input / (split + (1.0 - split) * post_transcription)
        lag_loss = 1.0 + growth_h / self._advance_h
        pause_exit = elongation_exit * lag_loss * np.where(self._two_lags, lag_loss, 1.0)
        return elongation_exit, pause_exit

    def initial(self, request_h, growth_h):
        """Balance cytosolic arrival and all growth and nuclear loss terms.

        Reference capture is 6/h at the free pair count after subtracting
        the balanced occupied count. Calibrate that per-pair coefficient
        here and keep it fixed until the next independent initialization.
        """
        request_h = np.asarray(request_h, dtype=float)
        if (
            request_h.shape != self.indices.shape or np.any(request_h < 0)
            or not np.all(np.isfinite(request_h)) or not np.isfinite(growth_h) or growth_h < 0
        ):
            raise ValueError("Expected nonnegative nuclear transcript requests and growth")
        if not self.size:
            return np.empty(0)
        loss_h = NUCLEAR_DECAY_H + growth_h
        mature, loaded = self._reference_export(request_h, loss_h)
        free = self._reference_pairs - loaded.sum()
        if free <= 0:
            raise ValueError("Reference nuclear RNA requests exceed the NXF1–NXT1 pool")
        self._capture_per_pair_h = CAPTURE_H / free

        def balanced():
            elongation_exit, pause_exit = self._upstream_feeds(mature, loss_h, growth_h)
            final_lag = elongation_exit / self._advance_h
            early_lag = np.where(
                self._two_lags, final_lag * (1.0 + growth_h / self._advance_h), 0.0,
            )
            precursor = ((1.0 - self._early_fraction) * elongation_exit
                         / (self._precursor_h + loss_h))
            processing = np.where(
                self._occupied, precursor * self._precursor_h / (self._process_h + loss_h), 0.0,
            )
            return pause_exit / self._pause_h, early_lag, final_lag, precursor, processing

        paused, early_lag, final_lag, precursor, processing = balanced()
        if self.machinery is not None:
            pol, _, u2, _ = self.machinery.ref_totals
            headroom = self.machinery.headroom
            # Preserve donor rates unless the reference would exceed the
            # available physical pool. In that case shorten the effective
            # dwell just enough to leave the stated reserve. The scale is
            # reported and is held fixed during subsequent perturbations.
            for _ in range(24):
                engaged = float(paused.sum() + early_lag.sum() + final_lag.sum())
                pol_scale = max(1.0, engaged / (headroom * pol))
                splice_scale = max(1.0, float(processing.sum()) / (headroom * u2))
                if pol_scale == 1.0 and splice_scale == 1.0:
                    break
                self._advance_h *= pol_scale
                self._pause_h *= pol_scale
                self._process_h[self._occupied] *= splice_scale
                self._reference_speed_scale *= pol_scale
                self._reference_splice_scale *= splice_scale
                paused, early_lag, final_lag, precursor, processing = balanced()
            self.machinery.calibrate(
                engaged=paused.sum() + early_lag.sum() + final_lag.sum(),
                processed=processing.sum(), precursor=precursor[self._occupied].sum(),
                paused=paused.sum(),
            )
        return np.column_stack((
            paused, early_lag, final_lag, precursor, processing, mature, loaded,
        )).ravel()

    def occupancy(self, state, active_copies):
        """Shared nuclear capacity. Freeze this for a sparse Jacobian."""
        if self.machinery is None:
            return None
        paused, first, final, precursor, processing, _, _ = (
            np.maximum(0.0, np.asarray(state).reshape(self._shape).T)
        )
        return self.machinery.occupancy(
            engaged=float(paused.sum() + first.sum() + final.sum()),
            processed=float(processing.sum()), precursor=float(precursor[self._occupied].sum()),
            paused=float(paused.sum()), active_copies=active_copies,
        )

    def export(self, state, active_copies, occupied_copies=None):
        """Export precedes loading. Realized growth only affects the derivative."""
        mature, loaded = np.maximum(0., np.asarray(state).reshape(self._shape)[:, 5:].T)
        nxf1, nxt1, nup62 = (max(0.0, active_copies[gene]) for gene in self._machinery)
        pairs = min(nxf1, nxt1)
        occupied = float(loaded.sum()) if occupied_copies is None else occupied_copies
        free = max(0.0, pairs - occupied)
        # After a rapid drop in competent pair count the available pairs
        # serve the loaded cohort until occupancy catches up.
        served = min(1.0, pairs / occupied) if occupied > 0 else 1.0
        channels = nup62 / self._reference_nup62
        capture = self._capture_per_pair_h * free * mature
        passage = channels * served * self._passage_h * loaded
        parallel = channels * self._parallel_h * mature
        return capture, passage, parallel, pairs, occupied, free, channels

    def flux(self, state, *, request_h, growth_h, active_copies, occupied_copies=None,
             export=None, occupancy=None, transcription_scale=1.0, splicing_scale=1.0,
             decay_relative=1.0):
        """Route RNA and retain the export machinery for reuse.

        The request refers to reference cytosolic arrival. Recruitment
        compensates for reference nuclear losses at current growth.
        This compensation uses the fixed reference export rates, so
        inhibited live export produces a backlog without driving new
        recruitment. The optional occupied_copies argument holds only
        the global export coupling fixed during Jacobian construction.
        `occupancy` similarly freezes Pol II and spliceosome capacity.
        Transcription and splicing scales act on new recruitment and
        new U2 engagement. Existing complexes can finish. The loss
        multiplier applies to completed nuclear RNA states.
        """
        if not all(np.isfinite(v) and v >= 0 for v in
                   (transcription_scale, splicing_scale, decay_relative)):
            raise ValueError("Nuclear activity scales must be finite and nonnegative")
        if not self.size:
            return NuclearRNAFlux(np.empty(0), np.empty(0), {}, np.empty(0), np.empty(0))
        stock = np.asarray(state).reshape(self._shape).T
        positive = np.maximum(stock, 0.0)
        paused, first, final, precursor, processing, mature, loaded = positive
        dilution = growth_h * stock
        degradation = self._loss_h[:, None] * positive
        degradation[3:] *= decay_relative
        loss_h = NUCLEAR_DECAY_H + growth_h
        reference_mature, _ = self._reference_export(request_h, loss_h)
        _, pause_exit = self._upstream_feeds(reference_mature, loss_h, growth_h)
        recruitment = pause_exit * (1.0 + growth_h / self._pause_h)

        pause = self._pause_h * paused
        advance = self._advance_h * first
        finish = self._advance_h * final
        early = self._early_fraction * finish
        handle = self._precursor_h * precursor
        resolved = self._process_h * processing
        if self.machinery is not None:
            if occupancy is None:
                occupancy = self.occupancy(state, active_copies)
            recruitment *= occupancy.transcription_drive * transcription_scale
            pause *= occupancy.pause_drive * occupancy.pol_served
            advance *= occupancy.pol_served
            finish *= occupancy.pol_served
            early = self._early_fraction * finish
            handle[self._occupied] *= (
                occupancy.recognition_drive * occupancy.u2_drive * splicing_scale
            )
            resolved *= occupancy.u2_served
        else:
            recruitment *= transcription_scale
            handle[self._occupied] *= splicing_scale

        if export is None:
            export = self.export(state, active_copies, occupied_copies)
        capture, passage, parallel, pairs, occupied, free, channels = export
        arrival = passage + parallel

        derivative = -dilution - degradation
        derivative[0] += recruitment - pause
        derivative[1] += self._two_lags * pause - advance
        derivative[2] += (~self._two_lags) * pause + advance - finish
        derivative[3] += finish - early - handle
        derivative[4] += self._occupied * handle - resolved
        derivative[5] += early + (~self._occupied) * handle + resolved - capture - parallel
        derivative[6] += capture - passage

        readouts = {
            "nuclear_rna_loci": float(len(self.indices)),
            "nuclear_rna_copies": float(stock.sum()),
            "nuclear_rna_recruitment_copies_h": float(recruitment.sum()),
            "nuclear_rna_pause_release_copies_h": float(pause.sum()),
            "nuclear_rna_capped_decay_copies_h": float(degradation[1:].sum()),
            "nuclear_rna_arrival_copies_h": float(arrival.sum()),
            "nuclear_rna_decay_copies_h": float(degradation.sum()),
            "nuclear_rna_dilution_copies_h": float(dilution.sum()),
            "nuclear_rna_pairs_free_copies": free,
            "nuclear_rna_pairs_active_copies": pairs,
            "nuclear_rna_loaded_copies": occupied,
            "nuclear_rna_channel_activity_relative": channels,
        }
        readouts.update((f"nuclear_rna_{layer}_profiles", float(count))
                        for layer, count in self.profile_counts.items())
        if occupancy is not None:
            readouts.update({
                "nuclear_pol_total_copies": occupancy.pol_total,
                "nuclear_pol_engaged_copies": occupancy.pol_engaged,
                "nuclear_pol_free_copies": occupancy.pol_free,
                "nuclear_u2_total_copies": occupancy.u2_total,
                "nuclear_u2_engaged_copies": occupancy.u2_engaged,
                "nuclear_u2_free_copies": occupancy.u2_free,
                "nuclear_recognition_bound_copies": occupancy.recognition_bound,
                "nuclear_transcription_drive": occupancy.transcription_drive,
                "nuclear_splicing_drive": occupancy.recognition_drive * occupancy.u2_drive,
                "nuclear_pause_drive": occupancy.pause_drive,
                "nuclear_reference_speed_scale": self._reference_speed_scale,
                "nuclear_reference_splice_scale": self._reference_splice_scale,
            })
        for index, gene in self._examples:
            readouts[f"nuclear_rna_{gene}_arrival_copies_h"] = float(arrival[index])
            readouts[f"nuclear_rna_{gene}_copies"] = float(stock[:, index].sum())
        return NuclearRNAFlux(derivative.T.ravel(), arrival, readouts, recruitment, degradation.sum(axis=0))
