"""Finite, shared nucleocytosolic Mg and Zn occupancy.

Sites come from delivered chains, with expression and protein turnover
owned upstream. Binding redistributes an element without consuming it.
Nuclear and cytosolic clients share the accessible non-matrix metal.
Matrix, secretory luminal, and other unresolved sites are outside this
balance. The pool is a defined exchangeable subset of cellular metal.

Free Mg is 0.7 mM in the reference, a borrowed mammalian cytosolic
estimate within 0.25–1 mM (PMID 12206391). ATP and ADP bind in non-matrix
water. Other nucleotides occupy the smaller cytosolic volume. The effective MgATP
Kd is 0.19 mM at pH 6.8, 150 mM K, 25 C (PMC2712039); ADP Kd 0.8 mM
is an assumed apparent value. Intrinsic MgATP and MgADP stability
constants differ by about 0.6 log units at 30 C, ionic strength 0.1 M
(PMID 6334536). Borrow the ATP value for GTP/UTP/CTP and the ADP
value for other NDPs. ADP's exchangeable fraction is assumed 0.05
from the guanylate model; the remainder is buffered elsewhere.

PGM1/2, PPA1 and PRPS1/2 keep one effective free-Mg site per chain and
GLUL keeps two. Their common 0.2 mM site Kd is an assumption. AK1
reads the Mg-bound share of exchangeable ATP and ADP as a reversible
rate proxy. Report nucleotide-bound magnesium once through the ligand
balance. Kinases, ATPases and nucleotide writers from the donor family
whose Mg accompanies the NTP are represented by that same Mg-NTP.

The reference 0.5 nM Zn and aaRS 0.025 nM Kd remain scenario values.
Tight groups include protein-bound Zn in approximate long-term exchange
across maturation and retirement. The equilibrium does not specify a
short-time metal exchange rate or assign catalytic gating to structural
sites. A fixed reference influx replaces growth dilution unless the
caller supplies its finite bath transport.
"""
from dataclasses import dataclass, field
import math
from typing import ClassVar

import numpy as np

from . import cofactor_clients
from .turnover import GROWTH_H_INV


# Retain the legacy gate rosters. New sites enter the finite inventory
# automatically when the caller provides the exact delivered cohort.
MG_SITES = ("PGM1", "PRPS1", "PRPS2", "PPA1", *cofactor_clients.MG_SITES)
ZN_SITES = ("AARS1", "CARS1", "TARS1")
STAGES = ("exchangeable_magnesium_fmol", "exchangeable_zinc_fmol")

_NTP = ("GTP", "UTP", "CTP")
_NDP = ("GDP", "UDP", "CDP")


# Rows are gene, accession and independent groups of (metal count, Kd).
# None uses the replaceable common Kd (mM for Mg, nM for Zn).
MG_CLIENTS = (
    # Two tight sites and one weak activating metal (PMC5971455,
    # PMC3824971). Use 1.8 mM for PPM1A and 14 mM for PPM1D from
    # recombinant human phosphopeptide assays. 0.05 mM for the core
    # contacts is assumed. The PPM1A weak scale is borrowed for PPM1B
    # (PMC13142519) and PPM1G (PMC3730172, bl_cof_ppm1g).
    ("PPM1A", "P35813", ((2, 0.05), (1, 1.8))),
    ("PPM1B", "O75688", ((2, 0.05), (1, 1.8))),
    ("PPM1D", "O15297", ((2, 0.05), (1, 14.0))),
    ("PPM1G", "O15355", ((2, 0.05), (1, 1.8))),
    # HAD catalytic sites (bl_cof_pgp, PUDP human structure PDB 9M7M).
    ("PGP", "A6NDG6", ((1, None),)),
    ("PUDP", "Q08623", ((1, None),)),
    # Retain two core activating contacts in these soluble phosphatases.
    # Further sites and inhibition at elevated Mg are unresolved
    # (PMC7948987, doi:10.1111/febs.13070). BPNT1 borrows the two-metal
    # catalytic core of its family (M-CSA 904, human structure PDB 2WEF).
    ("BPNT1", "O95861", ((2, None),)),
    ("INPP1", "P49441", ((2, None),)),
    ("IMPA1", "P29218", ((2, None),)),
    # bl_cof_gpcpd1 and bl_cof_me1 (PMID 7757881). One Mg per
    # catalytic chain site, with other divalent metals buffered. The
    # predominantly peroxisomal full-length IDI1 is outside this pool.
    ("GPCPD1", "Q9NPB8", ((1, None),)),
    ("ME1", "P48163", ((1, None),)),
)

ZN_CLIENTS = (
    # l08_ca_zinc, one catalytic Zn. Use the ~4 pM human apo-CA2 scale
    # in the in vitro binding literature (PMC9738544, PMID 23345045).
    # No unique CA1 protein/RNA cohort was measured.
    ("CA2", "P00918", ((1, 0.004),)),
    # bl_cof_ca13, human structure PDB 3D0N resolves one Zn per chain.
    ("CA13", "Q8N1Q1", ((1, None),)),
    # bl_cof_agtpbp1, a single M14 catalytic Zn. AGBL counterparts
    # lack usable protein matches in the HeLa freeze.
    ("AGTPBP1", "Q9UPW5", ((1, None),)),
    # bl_cof_blvra, recombinant human reductase (PMID 8631357).
    ("BLVRA", "P53004", ((1, None),)),
    # bl_cof_dusp12: use the two sites of the C-terminal structural
    # domain (PMC2755693; UniProt Q9UNI6). The catalytic phosphatase
    # domain functions separately from the C-terminal metal sites.
    ("DUSP12", "Q9UNI6", ((2, None),)),
    # NuRD catalytic sites in the existing chromatin branch. One Zn
    # per HDAC chain (human structures 4BKX and 4LXZ); affinity borrowed.
    ("HDAC1", "Q13547", ((1, None),)),
    ("HDAC2", "Q92769", ((1, None),)),
)

EXTENDED_MG_SITES = tuple(gene for gene, _, _ in MG_CLIENTS)
EXTENDED_ZN_SITES = tuple(gene for gene, _, _ in ZN_CLIENTS)
EXTENDED_GENES = tuple((gene, accession) for gene, accession, _ in (*MG_CLIENTS, *ZN_CLIENTS))
GENES = (("PGM1", "P36871"), ("AK1", "P00568"), ("PRPS1", "P60891"),
         ("PRPS2", "P11908"), ("AARS1", "P49588"), ("CARS1", "P49589"),
         ("TARS1", "P26639"), *EXTENDED_GENES)


@dataclass(frozen=True)
class Occupancy:
    zinc_fraction: float
    magnesium_fraction: dict
    magnesium_relative: dict
    free_magnesium_mM: float
    free_zinc_nM: float
    mgatp_mM: float
    mgadp_mM: float
    zinc_fraction_by_gene: dict = field(default_factory=dict)
    zinc_relative: dict = field(default_factory=dict)
    magnesium_nucleotide_fraction: dict = field(default_factory=dict)
    magnesium_protein_bound_fmol: float = 0.0
    magnesium_nucleotide_bound_fmol: float = 0.0
    zinc_protein_bound_fmol: float = 0.0


@dataclass(frozen=True)
class CofactorFlux:
    dstate_h: np.ndarray
    occupancy: Occupancy
    readouts: dict


def _grouped_sites(profiles):
    groups = {}
    for gene, sites in profiles.items():
        for count, kd in sites:
            groups.setdefault(kd, []).append((gene, count))
    return tuple((kd, tuple(clients)) for kd, clients in groups.items())


def _site_amounts(groups, delivered, scale):
    return tuple((sum(max(0.0, float(delivered.get(gene, 0.0))) * count
                      for gene, count in clients) * scale, kd)
                 for kd, clients in groups)


def _bound(free, terms):
    return sum(amount * free / (kd + free) for amount, kd in terms)


def _free_concentration(total, volume, terms):
    """Resolve a monotone finite ligand balance with positive capacities."""
    if total <= 0.0:
        return 0.0
    # The all-free endpoint bounds the root from above. The tangent at
    # zero bounds it from below and starts Newton close to high-affinity
    # Zn roots even when most of the total is held in protein.
    low, high = 0.0, total / volume
    free = total / (volume + sum(amount / kd for amount, kd in terms))
    for _ in range(32):
        residual = free * volume - total
        slope = volume
        for amount, kd in terms:
            denominator = kd + free
            residual += amount * free / denominator
            slope += amount * kd / denominator ** 2
        if abs(residual) <= 1e-13 * max(total, 1e-12):
            break
        if residual > 0.0:
            high = free
        else:
            low = free
        trial = free - residual / slope
        free = trial if low < trial < high else 0.5 * (low + high)
    return free


class Cofactors:
    """Shared rapid occupancy with one retained metal per eligible site."""

    stages: ClassVar[tuple[str, ...]] = STAGES

    def __init__(self, cytosol_pl, water_pl, *, reference_u, reference_atp_mM,
                 reference_adp_mM, reference_nucleotides_mM=None,
                 free_magnesium_mM=0.7, enzyme_mg_kd_mM=0.2,
                 mg_atp_kd_mM=0.19, mg_adp_kd_mM=0.8,
                 accessible_adp_fraction=0.05, free_zinc_nM=0.5, zinc_kd_nM=0.025):
        positive = (cytosol_pl, water_pl, free_magnesium_mM, enzyme_mg_kd_mM,
                    mg_atp_kd_mM, mg_adp_kd_mM, free_zinc_nM, zinc_kd_nM)
        if not all(math.isfinite(x) and x > 0 for x in positive):
            raise ValueError("Require positive volumes and metal binding constants")
        if not 0 <= accessible_adp_fraction <= 1:
            raise ValueError("Require an exchangeable ADP fraction in [0, 1]")
        self.cyt = float(cytosol_pl)
        self.water = float(water_pl)
        self.mg_kd = float(enzyme_mg_kd_mM)
        self.atp_kd = float(mg_atp_kd_mM)
        self.adp_kd = float(mg_adp_kd_mM)
        self.adp_fraction = float(accessible_adp_fraction)
        self._zn_kd_nM = float(zinc_kd_nM)
        self.zn_kd = self._zn_kd_nM * 1e-6 * self.cyt  # legacy amount scale, fmol
        self.growth_ref = float(GROWTH_H_INV)
        self._mg_sites = {gene: ((cofactor_clients.MG_SITE_COUNTS.get(gene, 1.0), self.mg_kd),)
                          for gene in MG_SITES}
        self._mg_sites.update({gene: tuple((count, self.mg_kd if kd is None else kd) for count, kd in sites)
                               for gene, _, sites in MG_CLIENTS})
        self._zn_sites = {gene: ((1, self._zn_kd_nM),) for gene in ZN_SITES}
        self._zn_sites.update({gene: tuple((count, self._zn_kd_nM if kd is None else kd) for count, kd in sites)
                               for gene, _, sites in ZN_CLIENTS})
        self._mg_groups = _grouped_sites(self._mg_sites)
        self._zn_groups = _grouped_sites(self._zn_sites)
        mg_sites, zn_sites = self._sites(reference_u)
        mg = float(free_magnesium_mM)
        zn = float(free_zinc_nM)
        ligands = self._ligands(reference_atp_mM, reference_adp_mM, reference_nucleotides_mM)
        self.ref_mg = mg * self.water + _bound(mg, mg_sites) + _bound(mg, ligands)
        self.ref_zn = zn * 1e-6 * self.cyt + _bound(zn, zn_sites)
        self.ref_fraction = self._fractions(mg, reference_atp_mM, reference_adp_mM)
        self.ref_zinc_fraction = self._site_fractions(zn, self._zn_sites)

    def _sites(self, active_u):
        scale = self.cyt / 1000.0
        return (_site_amounts(self._mg_groups, active_u, scale),
                _site_amounts(self._zn_groups, active_u, scale))

    def _ligands(self, atp, adp, other):
        # mM × pL = fmol, using each nucleotide owner's volume.
        ntp = max(0.0, atp) * self.water
        ndp = max(0.0, adp) * self.adp_fraction * self.water
        for name, value in (other or {}).items():
            amount = max(0.0, float(value)) * self.cyt
            if name in _NTP:
                ntp += amount
            elif name in _NDP:
                ndp += amount
            else:
                raise ValueError(f"Unsupported Mg nucleotide ligand {name}")
        return ((ntp, self.atp_kd), (ndp, self.adp_kd))

    @staticmethod
    def _site_fractions(free, profiles):
        return {gene: math.prod((free / (kd + free)) ** count for count, kd in sites)
                for gene, sites in profiles.items()}

    def _fractions(self, mg, atp, adp):
        atp = max(0.0, atp)
        adp = max(0.0, adp) * self.adp_fraction
        mgatp = atp * mg / (self.atp_kd + mg)
        mgadp = adp * mg / (self.adp_kd + mg)
        ak = (mgatp + mgadp) / (atp + adp) if atp + adp else 0.0
        fractions = self._site_fractions(mg, self._mg_sites)
        return {**fractions, "AK1": ak}

    def initial(self):
        return np.array((self.ref_mg, self.ref_zn))

    def occupancy(self, state, *, active_u, atp_mM, adp_mM, nucleotides_mM=None):
        """Partition metal on delivered chains before catalytic inhibition."""
        mg_sites, zn_sites = self._sites(active_u)
        total_mg, total_zn = np.maximum(0.0, np.asarray(state))
        ligands = self._ligands(atp_mM, adp_mM, nucleotides_mM)
        mg = _free_concentration(total_mg, self.water, (*mg_sites, *ligands))
        zn = _free_concentration(total_zn, 1e-6 * self.cyt, zn_sites)
        zn_fraction = zn / (self._zn_kd_nM + zn)
        fractions = self._fractions(mg, atp_mM, adp_mM)
        relative = {g: f / self.ref_fraction[g] if self.ref_fraction[g] else 0.0
                    for g, f in fractions.items()}
        zinc_fractions = self._site_fractions(zn, self._zn_sites)
        zinc_relative = {gene: fraction / self.ref_zinc_fraction[gene]
                         for gene, fraction in zinc_fractions.items()}
        ntp_fraction = mg / (self.atp_kd + mg)
        ndp_fraction = mg / (self.adp_kd + mg)
        return Occupancy(
            zn_fraction, fractions, relative, mg, zn,
            max(0.0, atp_mM) * ntp_fraction,
            max(0.0, adp_mM) * self.adp_fraction * ndp_fraction,
            zinc_fractions, zinc_relative,
            {**dict.fromkeys(("ATP", *_NTP), ntp_fraction), **dict.fromkeys(("ADP", *_NDP), ndp_fraction)},
            _bound(mg, mg_sites), _bound(mg, ligands), _bound(zn, zn_sites),
        )

    def flux(self, state, *, active_u, atp_mM, adp_mM, growth_h, nucleotides_mM=None, occupancy=None):
        occ = occupancy or self.occupancy(state, active_u=active_u, atp_mM=atp_mM,
                                         adp_mM=adp_mM, nucleotides_mM=nucleotides_mM)
        # Metal bound to a degraded protein returns to free solution by
        # equilibrium. The only element loss in this pool is dilution.
        derivative = (self.growth_ref * np.array((self.ref_mg, self.ref_zn))
                      - growth_h * np.asarray(state))
        return CofactorFlux(derivative, occ, {
            "cofactor_magnesium_fmol": float(state[0]),
            "cofactor_zinc_fmol": float(state[1]),
            "cofactor_free_magnesium_mM": occ.free_magnesium_mM,
            "cofactor_free_zinc_nM": occ.free_zinc_nM,
            "cofactor_mgatp_mM": occ.mgatp_mM,
            "cofactor_mgadp_mM": occ.mgadp_mM,
            "cofactor_zinc_fraction": occ.zinc_fraction,
            "cofactor_mg_protein_bound_fmol": occ.magnesium_protein_bound_fmol,
            "cofactor_mg_nucleotide_bound_fmol": occ.magnesium_nucleotide_bound_fmol,
            "cofactor_zn_protein_bound_fmol": occ.zinc_protein_bound_fmol,
            **{f"cofactor_{g}_mg_fraction": f for g, f in occ.magnesium_fraction.items()},
            **{f"cofactor_{g}_zn_fraction": f for g, f in occ.zinc_fraction_by_gene.items()},
        })
