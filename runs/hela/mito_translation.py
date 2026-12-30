"""Imported mitochondrial translation machinery for the aggregate mt product.

The cell supplies delivered nuclear-encoded chain amounts in HeLa U.
This module partitions some of those chains among assembly and
translation functions, then returns one relative mitochondrial supply
factor. Apply it to the existing aggregate protein request and
completion rate. The existing product amount feeds respiration, and
its established energy, translation, and turnover paths apply once.

The 28S and 39S models count the matched structural protein slots.
Published human mitoribosomes contain 12S and 16S rRNAs and a structural
tRNA, whose availability remains implicit here. The imported translation
factors operate on the resident translatable messages and tRNAs.
"""

from dataclasses import dataclass, field
from math import isfinite, sqrt
from types import MappingProxyType
from typing import Mapping


# Human structural assignments from PDB 3J9M and PMC11638073 (30
# distinct 28S and 52 distinct 39S proteins). Letter-coded gene symbols
# are mS29/DAP3, mS37/GADD45GIP1, mS38/AURKAIP1 and mS39/PTCD3.
# All listed pairs join uniquely by accession and gene across frozen
# HeLa turnover and template inputs. Smaller subsets of the structural
# sites without a unique match stay in the reference condition.
SSU = (
    ("MRPS2", "Q9Y399"), ("MRPS5", "P82675"), ("MRPS6", "P82932"),
    ("MRPS7", "Q9Y2R9"), ("MRPS9", "P82933"), ("MRPS10", "P82664"),
    ("MRPS11", "P82912"), ("MRPS12", "O15235"), ("MRPS14", "O60783"),
    ("MRPS15", "P82914"), ("MRPS16", "Q9Y3D3"), ("MRPS22", "P82650"),
    ("MRPS23", "Q9Y3D9"), ("MRPS24", "Q96EL2"), ("MRPS25", "P82663"),
    ("MRPS26", "Q9BYN8"), ("MRPS27", "Q92552"), ("MRPS28", "Q9Y2Q9"),
    ("MRPS30", "Q9NP92"), ("MRPS31", "Q92665"), ("MRPS33", "Q9Y291"),
    ("MRPS34", "P82930"), ("MRPS35", "P82673"), ("DAP3", "P51398"),
    ("GADD45GIP1", "Q8TAE8"), ("AURKAIP1", "Q9NWT8"), ("PTCD3", "Q96EY7"),
)
LSU = (
    ("MRPL1", "Q9BYD6"), ("MRPL2", "Q5T653"), ("MRPL3", "P09001"),
    ("MRPL4", "Q9BYD3"), ("MRPL9", "Q9BYD2"), ("MRPL10", "Q7Z7H8"),
    ("MRPL11", "Q9Y3B7"), ("MRPL13", "Q9BYD1"), ("MRPL14", "Q6P1L8"),
    ("MRPL15", "Q9P015"), ("MRPL16", "Q9NX20"), ("MRPL17", "Q9NRX2"),
    ("MRPL18", "Q9H0U6"), ("MRPL19", "P49406"), ("MRPL20", "Q9BYC9"),
    ("MRPL21", "Q7Z2W9"), ("MRPL22", "Q9NWU5"), ("MRPL23", "Q16540"),
    ("MRPL24", "Q96A35"), ("MRPL27", "Q9P0M9"), ("MRPL28", "Q13084"),
    ("MRPL32", "Q9BYC8"), ("MRPL33", "O75394"), ("MRPL34", "Q9BQ48"),
    ("MRPL35", "Q9NZE8"), ("MRPL37", "Q9BZE1"), ("MRPL38", "Q96DV4"),
    ("MRPL39", "Q9NYK5"), ("MRPL40", "Q9NQ50"), ("MRPL41", "Q8IXM3"),
    ("MRPL42", "Q9Y6G3"), ("MRPL43", "Q8N983"), ("MRPL44", "Q9H9J2"),
    ("MRPL47", "Q9HD33"), ("MRPL48", "Q96GC5"), ("MRPL49", "Q13405"),
    ("MRPL50", "Q8N5N7"), ("MRPL51", "Q4U2R6"), ("MRPL52", "Q86TS9"),
    ("MRPL53", "Q96EL3"), ("MRPL54", "Q6P161"), ("MRPL55", "Q7Z7F7"),
    ("MRPL57", "Q9BQC6"), ("MRPL58", "Q14197"),
)
# MRPL58 is the structural ICT1 copy. The donor's separately supplied
# soluble ICT1 rescue activity is outside this scope. MRPS36/KGD4 is
# not a structural slot in the modern human roster.

# These protein matches are exact and the independently frozen
# HeLa-S3 RNA rows use positive values from both ENCODE ENCSR000CPR
# replicates (ENCFF068HUH, ENCFF217SNF, GENCODE V29). The originals
# lack a unique transcript stock. Program can use these four if
# they were added to its existing expression template registry.
ENCODE_SSU = (("MRPS17", "Q9Y2R5"),)
ENCODE_LSU = (("MRPL12", "P52815"), ("MRPL30", "Q8TCC3"), ("MRPL45", "Q9BRJ2"))
ENCODE_GENES = (*ENCODE_SSU, *ENCODE_LSU)
ENCODE_TEMPLATE_TPM = {
    "MRPS17": ("ENSG00000239789.5", 35.72, 26.79),
    "MRPL12": ("ENSG00000262814.7", 26.67, 63.32),
    "MRPL30": ("ENSG00000185414.19", 83.00, 65.96),
    "MRPL45": ("ENSG00000278845.4", 103.84, 107.86),
}
TEMPLATE_TPM = {gene: (rep1 + rep2) / 2 for gene, (_, rep1, rep2) in ENCODE_TEMPLATE_TPM.items()}

# One structural copy per slot except the six bL12m chains in the
# 39S stalk, per the human assembly structures (PMC11638073 ST1).
STOICHIOMETRY = {"MRPL12": 6}
MACHINERY = (
    ("ERAL1", "O75616"), ("METTL15", "A6NJ78"), ("METTL17", "Q9H7H0"),
    ("MTERF4", "Q7Z6M4"), ("NSUN4", "Q96CB9"), ("MRM2", "Q9UI43"),
    ("MRM3", "Q9HC36"), ("MTG1", "Q9BT17"), ("MTG2", "Q9H4K7"),
    ("GTPBP6", "O43824"), ("DDX28", "Q9NUL7"), ("MALSU1", "Q96EH3"),
    ("LRPPRC", "P42704"), ("SLIRP", "Q9GZT3"),
    ("MTIF2", "P46199"), ("MTIF3", "Q9H2K0"), ("MTFMT", "Q96DP5"),
    ("TUFM", "P49411"), ("TSFM", "P43897"), ("GFM1", "Q96RP9"),
    ("MTRF1L", "Q9UGC7"), ("MTRF1", "O75570"), ("MRRF", "Q96E11"),
    ("GFM2", "Q969S9"), ("MTRFR", "Q9H3J6"), ("MTRES1", "Q9P0P8"),
    ("OXA1L", "Q15070"),
)
GENES = (*SSU, *LSU, *MACHINERY)
MEMBRANE_GENES = ("OXA1L",)
MATRIX_GENES = tuple(gene for gene, _ in (*GENES, *ENCODE_GENES) if gene not in MEMBRANE_GENES)


def matrix_genes(genes):
    """Select matrix-facing imported chains from the expression inventory."""
    return tuple(gene for gene in genes if gene in MATRIX_GENES)


def _bound(a, b, kd):
    """Rapid 1:1 occupancy with both partner amounts finite."""
    discriminant = (a - b) ** 2 + kd * (2.0 * (a + b) + kd)
    return 2.0 * a * b / (a + b + kd + sqrt(discriminant))


@dataclass(frozen=True)
class Capacity:
    supply_relative: float
    readouts: dict[str, float]


@dataclass(frozen=True)
class MitoTranslation:
    reference_active_u: Mapping[str, float]
    # Assume a common spare accessible-subunit ceiling of 30% above
    # the scarcest reference slot of each structural subunit. Baseline
    # excess measured chains beyond this are retained in unassembled
    # or otherwise occupied pools. A true upper bound from all
    # matched structural chains is reported separately.
    subunit_headroom: float = 1.30
    # The aggregate lacks an explicit turnover state for already
    # mature mitoribosomes. Assume resident particles contribute 35%
    # of the response after an isolated maturation-helper depletion.
    resident_fraction: float = 0.35
    # NSUN4 has a 12S rRNA role outside its 39S complex with MTERF4
    # (PMIDs 21531335, 23022348; l03_nsun4/l06_mterf4). Split its
    # available pool between the two functions; 0.5 is an estimate.
    nsun4_lsu_fraction: float = 0.5
    # An LSU assembly intermediate captures one TUFM per MTG2
    # (l03_mtg2_tufm; PDB 7O9M family). Assume a reversible 0.03 µM
    # contact and 50% of the active MTG2 eligible for this intermediate.
    mtg2_tufm_kd_u: float = 0.03
    mtg2_assembly_fraction: float = 0.5
    # mtDNA, rRNA and tRNAs are existing reference conditions. Let
    # imported capacity support a modest increase above reference.
    max_supply_relative: float = 1.30
    _ref: Mapping[str, float] = field(init=False, repr=False)
    _ssu: tuple = field(init=False, repr=False)
    _lsu: tuple = field(init=False, repr=False)
    _ssu_fraction: tuple = field(init=False, repr=False)
    _lsu_fraction: tuple = field(init=False, repr=False)
    _ref_occupancies: Mapping[str, float] = field(init=False, repr=False)

    def __post_init__(self):
        ref = {gene: float(self.reference_active_u[gene]) for gene, _ in GENES}
        ref.update((gene, float(self.reference_active_u[gene]))
                   for gene, _ in ENCODE_GENES if gene in self.reference_active_u)
        if any(not isfinite(v) or v <= 0.0 for v in ref.values()):
            raise ValueError("Positive delivered reference mitochondrial translation factors required")
        object.__setattr__(self, "_ref", MappingProxyType(ref))
        for attr, pairs in (("_ssu", (*SSU, *ENCODE_SSU)), ("_lsu", (*LSU, *ENCODE_LSU))):
            slots = tuple((g, STOICHIOMETRY.get(g, 1)) for g, _ in pairs if g in ref)
            limit = min(ref[g] / count for g, count in slots)
            fractions = tuple(min(1.0, self.subunit_headroom * limit * count / ref[g])
                              for g, count in slots)
            object.__setattr__(self, attr, slots)
            object.__setattr__(self, attr + "_fraction", fractions)
        object.__setattr__(self, "_ref_occupancies", MappingProxyType(self._occupancies(ref)))

    def _occupancies(self, c):
        ssu = min(c[g] / count * f for (g, count), f in zip(self._ssu, self._ssu_fraction, strict=True))
        lsu = min(c[g] / count * f for (g, count), f in zip(self._lsu, self._lsu_fraction, strict=True))
        lsu_nsun4 = min(c["MTERF4"], c["NSUN4"] * self.nsun4_lsu_fraction)
        ssu_nsun4 = c["NSUN4"] - lsu_nsun4
        tufm_link = _bound(c["TUFM"], c["MTG2"] * self.mtg2_assembly_fraction, self.mtg2_tufm_kd_u)
        return {
            "structural_28s_u": ssu, "structural_39s_u": lsu,
            "structural_28s_stock_ceiling_u": min(c[g] / count for g, count in self._ssu),
            "structural_39s_stock_ceiling_u": min(c[g] / count for g, count in self._lsu),
            "nsun4_12s_u": ssu_nsun4, "nsun4_mterf4_u": lsu_nsun4,
            "tufm_mtg2_u": tufm_link, "tufm_elongation_u": c["TUFM"] - tufm_link,
            "lrpprc_slirp_u": min(c["LRPPRC"], c["SLIRP"]),
            "rescue_u": min(c["MTRFR"], c["MTRES1"]),
            "oxa1l_u": c["OXA1L"],
        }

    def availability(self, active_u):
        """Read the existing matrix and insertase pools, then scale mt supply."""
        c = {gene: float(active_u[gene]) for gene in self._ref}
        if any(not isfinite(v) for v in c.values()):
            raise ValueError("Finite delivered mitochondrial translation factors required")
        c = {gene: max(0.0, value) for gene, value in c.items()}
        live = self._occupancies(c)
        ref = self._ref_occupancies

        def chains(gene):
            return c[gene] / self._ref[gene]

        def occupancy(name):
            return live[name] / ref[name]

        def resident(helper):
            return self.resident_fraction + (1.0 - self.resident_fraction) * min(1.0, helper)

        # ERAL1 transiently binds 12S in l03_eral1, and METTL15/METTL17
        # support late 28S maturation (PMC11638073). The l03_nsun4 role
        # assists this arm with the remaining NSUN4 sites.
        ssu_helper = min(chains("ERAL1"), chains("METTL15"), chains("METTL17"), occupancy("nsun4_12s_u"))
        ssu_available = live["structural_28s_u"] * resident(ssu_helper)
        # Reuse l03_mtg2, l06_mterf4, l03_malsu1, and human LSU
        # intermediates PDB 7O9M/7OF3. Other partners in the MALSU1
        # checkpoint (uORF MIEF1 and mt-ACP) are held at the reference
        # so its respiratory/Fe–S partition is not allocated twice.
        lsu_helper = min(occupancy("nsun4_mterf4_u"), occupancy("tufm_mtg2_u"),
                         chains("MRM2"), chains("MRM3"), chains("MTG1"), chains("GTPBP6"),
                         chains("DDX28"), chains("MALSU1"))
        lsu_available = live["structural_39s_u"] * resident(lsu_helper)
        ribosome = min(ssu_available, lsu_available)
        ribosome_relative = ribosome / min(ref["structural_28s_u"], ref["structural_39s_u"])

        # Human leaderless initiation, PMC12265510 and l03_mtif2/3.
        # MTIF2 supplies both initial routes. MTIF3/formylated
        # initiator support is partial because 55S can initiate with
        # unformylated Met-tRNA. MTFMT activity uses matrix folate
        # under the existing reference condition.
        initiation = chains("MTIF2") * (0.65 + 0.35 * min(1.0, chains("MTIF3"), chains("MTFMT")))
        # l03_mtg2_tufm, l03_terminal_arg and l03_gfm1. TUFM reserved
        # by the maturation route cannot also deliver aminoacyl tRNA.
        elongation = min(occupancy("tufm_elongation_u"), chains("TSFM"), chains("GFM1"))
        # l03_mtrf1 and l03_gfm1: the two noncanonical stops depend on
        # MTRF1. Use gene count as the proxy weight within the fixed
        # aggregate. One route cannot substitute for the other.
        canonical = min(self.max_supply_relative, chains("MTRF1L"))
        noncanonical = min(self.max_supply_relative, chains("MTRF1"))
        termination = (11.0 * canonical + 2.0 * noncanonical) / 13.0
        # Recycling requires MRRF + GFM2 on post-termination 55S.
        # Rescue assists only stalled subunits, not all new protein.
        recycling = min(chains("MRRF"), chains("GFM2"))
        rescue = 0.80 + 0.20 * min(1.0, occupancy("rescue_u"))
        # PMC11637978: one LRPPRC–SLIRP interaction promotes delivery
        # with transcript-specific effects. Keep a 40% direct route.
        message = 0.40 + 0.60 * min(1.0, occupancy("lrpprc_slirp_u"))
        # PMC7610362 and l03_mrpl45: a complete membrane-docked
        # mitoribosome and OXA1L jointly constrain nascent insertion.
        # The mL45 slot is already in normal 39S when matched. OXA1L
        # is an independent concurrent capacity, no delayed cargo stock.
        insertase = occupancy("oxa1l_u")
        factor = (min(self.max_supply_relative, ribosome_relative, initiation, elongation,
                      termination, recycling, insertase) * message * rescue)
        reads = {
            **{f"mito_translation_{key}": amount for key, amount in live.items()},
            "mito_translation_available_28s_u": ssu_available,
            "mito_translation_available_39s_u": lsu_available,
            "mito_translation_complete_55s_u": ribosome,
            "mito_translation_ribosome_relative": ribosome_relative,
            "mito_translation_initiation_relative": initiation,
            "mito_translation_elongation_relative": elongation,
            "mito_translation_termination_relative": termination,
            "mito_translation_recycling_relative": recycling,
            "mito_translation_insertase_relative": insertase,
            "mito_translation_mrna_delivery_relative": message,
            "mito_translation_rescue_relative": rescue,
            "mito_translation_supply_relative": factor,
        }
        return Capacity(factor, reads)
