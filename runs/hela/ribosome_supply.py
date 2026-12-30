"""rRNA supply and assembly of the existing cytosolic ribosome pool.

One Pol I 47S yields one 18S and one 5.8S/28S set. Pol III supplies
one 5S separately. Human SSU processome structures (PMID 34516797),
NMD3-bound pre-60S structures (PMID 32669547) and donor l05_processome,
l04_ddx55, l05_nmd3 and l08_lsg1 motivate this order. The two processed
RNA stocks represent assembly-ready subunit equivalents. Actual protein
sets come from the existing aggregate ribosomal-protein synthesis and
turnover. No additional protein synthesis or peptide cost is incurred.

Approximate human lengths are 13,357 nt for 47S, 1,869 nt for 18S,
157 nt for 5.8S, 5,070 nt for 28S and 121 nt for 5S. Human rDNA
reference U13369 and 5S RNA references motivate these rounded lengths.
Use 67% GC for all rRNAs, split equally within GC and AU. This is a
replaceable composition approximation, particularly for the spacers.
The vector order throughout is ATP, CTP, GTP, UTP. NTP incorporation
releases one PPi per nucleotide in the effective accounting. Excised
spacers and degraded RNA return NMPs, not ready-to-use NTPs.

The 2% spare protein-set allowance, processing residence times, 0.05/h
precursor loss, and kinetic ceilings are assumptions. The complete
protein set is a pooled mass equivalent, not a measured limiting
individual ribosomal protein. Coordinated rRNA transcription receives
25% basal drive plus 75% drive proportional to actual RP completion.
The latter is a feedback approximation, not a molecular interaction.
Assembly is bounded by available processed RNA, 5S, free RP equivalents
and the matched live processing and export factors. These are effective
available capacities, with a calibrated twofold reference headroom
when an assumed turnover would otherwise be too small. This does not
resolve all assembly factors, nuclear import, abortive processing or
individual subunit exchange.

DDX55, GTPBP4, NMD3/XPO1/Ran and LSG1 motivate a minimum assumed
one ATP and three GTP hydrolyses per completed 80S. Nucleotide
replenishment and phosphate accounting belong to the shared cell.
"""

from dataclasses import dataclass

import numpy as np

from .energetics import MOLECULES_PER_FMOL


GENES = (
    ("POLR1A", "O95602"), ("POLR1B", "Q9H9Y6"),
    ("POLR1E", "Q9GZS1"), ("POLR1F", "Q3B726"),
    ("RRN3", "Q9NYV6"), ("UBTF", "P17480"),
    ("POLR3A", "O14802"), ("POLR3B", "Q9NW08"),
    ("GTF3A", "Q92664"), ("BRF1", "Q92994"), ("BDP1", "A6H8Y1"), ("TBP", "P20226"),
    ("NCL", "P19338"), ("UTP3", "Q9NQZ2"), ("UTP6", "Q9NYH9"),
    ("UTP11", "Q9Y3A2"), ("UTP15", "Q8TED0"), ("UTP20", "O75691"),
    ("DDX55", "Q8NHQ9"), ("GTPBP4", "Q9BZE4"), ("NMD3", "Q96D46"),
    ("XPO1", "O14980"), ("RAN", "P62826"), ("LSG1", "Q9H089"),
)

PRE47 = 13357.
SMALL = 1869.
LARGE = 157. + 5070.
FIVE = 121.
MATURE = SMALL + LARGE + FIVE
BASES = np.array([.165, .335, .335, .165])
LENGTHS = np.array((PRE47, FIVE, SMALL, LARGE, MATURE))
STAGES = ("pre47_u", "five_s_u", "small_u", "large_u", "functional_u")
INDEX = {name: i for i, name in enumerate(STAGES)}


@dataclass(frozen=True)
class RibosomeFlux:
    dstate_h: np.ndarray
    ntp_fmol_h: np.ndarray
    nmp_fmol_h: np.ndarray
    atp_to_adp_fmol_h: float
    gtp_to_gdp_fmol_h: float
    readouts: dict


class RibosomeSupply:
    stages = STAGES

    def __init__(self, program, reference_u, copies_per_u, *, reference_ntp_mM=(2., .5, .5, .5)):
        self.reference_u = reference_u
        self.copies_per_u = copies_per_u
        self.reference_ntp_mM = np.asarray(reference_ntp_mM, dtype=float)
        self.particles = program.particles / copies_per_u
        self.loss_h = float(program.intrinsic[program.r])
        self.reference_growth_h = float(program.c.growth)
        self.join_h = max(6., 2. * (self.loss_h + self.reference_growth_h) / .02)
        self.process_h = 6.
        self.intermediate_loss_h = .05
        self.spare_fraction = .02
        self.reference_join = self.particles * (self.loss_h + self.reference_growth_h)
        j = self.reference_join
        intermediate_loss = self.intermediate_loss_h + self.reference_growth_h
        subunit = j / self.join_h
        process = j + intermediate_loss * subunit
        pre = process / self.process_h
        self._initial = np.array([pre, subunit, subunit, subunit, self.particles])
        self.reference_pre47 = process + intermediate_loss * pre
        self.reference_five = j + intermediate_loss * subunit
        self.reference_ntp_fmol_h = ((PRE47 * self.reference_pre47 + FIVE * self.reference_five)
                                     * self._fmol_per_u * BASES)
        self.reference_nmp_fmol_h = self._nmp(
            pre, subunit, subunit, subunit, self.particles, process,
            self.loss_h * self.particles,
        )
        # Each limit uses live competent chains. Assumed reuse rates are
        # raised if needed to allow twice the reference throughput. The
        # effective rate includes the unobserved active compartment fraction.
        groups = (
            (("POLR1A", "POLR1B", "POLR1E", "POLR1F", "RRN3", "UBTF"), 10., self.reference_pre47),
            (("POLR3A", "POLR3B", "GTF3A", "BRF1", "BDP1", "TBP"), 60., self.reference_five),
            (("NCL", "UTP3", "UTP6", "UTP11", "UTP15", "UTP20"), 60., process),
            (("DDX55", "GTPBP4", "NMD3", "XPO1", "RAN", "LSG1"), 60., j),
        )
        self.limits = []
        for genes, turnover, demand in groups:
            ref = min(max(0., reference_u[g]) for g in genes)
            if ref <= 0:
                raise ValueError(f"Missing reference ribosome assembly factor in {genes}")
            self.limits.append((genes, max(turnover, 2. * demand / ref)))

    @property
    def _fmol_per_u(self):
        return self.copies_per_u / MOLECULES_PER_FMOL

    def inventory(self, state):
        """Ribonucleotides including incoming precursors, fmol per cell."""
        return (LENGTHS @ state) * self._fmol_per_u * BASES

    def initial(self):
        return self._initial.copy()

    def capacity(self, state, rp_total_u):
        """Functional RNA-bearing 80S, bounded by the existing RP stock."""
        return min(max(0., float(state[4])), max(0., float(rp_total_u)))

    def _nmp(self, pre, five, small, large, mature, process, mature_loss):
        # All intrinsic loss releases RNA; growth dilution releases none.
        loss = self.intermediate_loss_h
        nt = (PRE47 * pre + FIVE * five + SMALL * small + LARGE * large) * loss
        nt += (PRE47 - SMALL - LARGE) * process + MATURE * mature_loss
        return nt * self._fmol_per_u * BASES

    def flux(self, state, *, rp_total_u, rp_completed_u_h, active_u, growth_h, ntp_mM,
             transport_capacity_u_h):
        pre, five, small, large, mature = np.maximum(0., np.asarray(state))
        ntp = np.maximum(0., np.asarray(ntp_mM, dtype=float))
        if ntp.shape != (4,) or self.reference_ntp_mM.shape != (4,):
            raise ValueError("Use ATP, CTP, GTP, UTP concentrations in mM")
        half = .080
        ref_sat = self.reference_ntp_mM / (half + self.reference_ntp_mM)
        sat = ntp / (half + ntp)
        ntp_gate = min(1., float(np.min(sat / np.maximum(ref_sat, 1e-30))))
        caps = [min(max(0., active_u[g]) for g in genes) * rate for genes, rate in self.limits]
        ref_completed = (1. + self.spare_fraction) * self.reference_join
        drive = .25 + .75 * max(0., rp_completed_u_h) / max(ref_completed, 1e-30)
        tx47 = min(self.reference_pre47 * drive * ntp_gate, caps[0] * ntp_gate)
        tx5 = min(self.reference_five * drive * ntp_gate, caps[1] * ntp_gate)
        process = min(self.process_h * pre, caps[2])
        free_rp = max(0., rp_total_u - mature)
        # Both subunits require passage. Share two pore slots and Ran
        # cycles with the other nuclear clients. Assume two independent
        # export events, plus LSG1 turnover after cytosolic arrival.
        join = min(self.join_h * min(five, small, large, free_rp), caps[3] * ntp_gate,
                   transport_capacity_u_h * 0.5)
        loss = self.intermediate_loss_h
        dmature = self.loss_h * mature
        derivative = np.array([
            tx47 - process - (loss + growth_h) * pre,
            tx5 - join - (loss + growth_h) * five,
            process - join - (loss + growth_h) * small,
            process - join - (loss + growth_h) * large,
            join - dmature - growth_h * mature,
        ])
        ntp_used = (PRE47 * tx47 + FIVE * tx5) * self._fmol_per_u * BASES
        nmp = self._nmp(pre, five, small, large, mature, process, dmature)
        events = join * self._fmol_per_u
        return RibosomeFlux(
            derivative, ntp_used, nmp, events, 3. * events,
            {"ribosome_rrna_47s_u_h": tx47, "ribosome_rrna_5s_u_h": tx5,
             "ribosome_processing_u_h": process, "ribosome_join_u_h": join,
             "ribosome_functional_u": self.capacity(state, rp_total_u),
             "ribosome_free_rp_sets_u": free_rp, "ribosome_ntp_gate": ntp_gate,
             "ribosome_rrna_drive": drive},
        )
