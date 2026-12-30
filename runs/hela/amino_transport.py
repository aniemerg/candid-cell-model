"""Live surface transport and competition for modeled free amino acids.

The carrier table projects selected SC03 routes onto HeLa's existing free
pools. Protein synthesis, delivery, and turnover are owned by expression.
The local bath is buffered except for glutamine, whose signed change is
part of Fuel's uptake balance. Na and K exchanges share the pump's
gradients. Protons and chloride have buffered activities.
Only the overlapping part of the old charging boundary is removed.

L-amino acids are modeled separately. The DMEM cystine concentration is
not used as a reduced cysteine concentration, and xCT, lysosomal SNAT7/9
and other organelle routes need their own substrate and location bridges.
Free Asn and Asp remain with the separate charging model. ASCT2, SNAT1
and SNAT2 remain with Fuel.
"""

from dataclasses import dataclass
import math

import numpy as np

from .charging import CHARGED, FREE


AA = CHARGED
AA_I = {aa: i for i, aa in enumerate(AA)}
FREE_I = np.array([AA_I[aa] for aa in FREE], dtype=np.intp)
GLN, GLU = AA_I["Q"], AA_I["E"]
CD98 = ("SLC3A2", "P08195")

# Gibco 11965 high-glucose DMEM formulation, rounded mM.
# https://www.thermofisher.com/us/en/home/technical-resources/media-formulation.8.html
# The caller supplies
# the actual glutamine concentration, independently of the 4 mM in 11965.
# Ala, Pro, Glu and reduced Cys are assumed serum/medium contributions.
DMEM_MILLIMOLAR = dict(A=0.10, C=0.005, E=0.05, F=0.40, G=0.40, H=0.20,
                       I=0.80, K=0.80, L=0.80, M=0.20, P=0.05, Q=4.0,
                       R=0.40, S=0.40, T=0.80, V=0.80, W=0.078, Y=0.40)


@dataclass(frozen=True)
class Carrier:
    name: str
    gene: str
    accession: str
    substrate_km_mM: dict[str, float]
    turnover_h: float
    inward_partition: float = 1.0
    surface_fraction: float = 0.5
    ions_in: tuple[float, float, float, float] = (0.0, 0.0, 0.0, 0.0)  # Na, K, H, Cl


# Turnovers per surface chain (cycles/h) and fractions of delivered chains
# at the plasma membrane are effective scenarios. Within each row one site
# is shared by all listed substrates. The inward partition approximates
# the stationary ion and voltage drive for a net permeation route. It is
# a concentration ratio, with 1 meaning neutral facilitated transport.
CARRIERS = (
    # l08_lat1, Nicklin et al. (PMID 19203585). Proteoliposome His
    # midpoint 0.0226 mM out and 0.87 mM in with cholesterol (Fig. 2,
    # doi:10.1038/s41598-020-73757-y). Other Kms and face ratios assumed.
    Carrier("lat1", "SLC7A5", "Q01650",
            dict(F=0.05, H=0.0226, I=0.10, L=0.10, M=0.08, Q=1.0,
                 V=0.10, W=0.08, Y=0.08), 120.0),
    # l08_ylat2, met_ylat2_arginine, RHEA:70831/70835/70847/70843.
    # Borrow 0.185 mM Arg and 0.201 mM Leu (PMID 16785209, Xenopus
    # oocytes). Neutral and cationic occupancy share both faces. The
    # driving Na ratio is assumed 10; Lys and other neutral Kms are assumed.
    Carrier("ylat2", "SLC7A6", "Q92536",
            dict(A=0.10, C=0.40, H=0.201, K=0.185, L=0.201, M=0.201,
                 Q=0.40, R=0.185), 100.0, inward_partition=10.0),
    # l06_asct1, met_asct1_alanine and l08_asct1_cys. Borrow the
    # 0.077 mM Ser scale from mammalian expressed ASCT1 (PMC8773628).
    # Na supports exchange in both orientations. Use electroneutral
    # substrate/Na exchange as reported by Zerangue and Kavanaugh (PMID 8910405).
    Carrier("asct1", "SLC1A4", "P43007", dict(A=0.10, C=0.40, S=0.077, T=0.15), 90.0),
    # l08_cat1 and l08_cat2, human CAT-1/2B Arg Km 0.11/0.32 mM
    # (PMID 9174363). Lys uses each Arg scale. Assume CAT2B and a
    # cation accumulation ratio of 7, roughly a -50 mV membrane potential.
    Carrier("cat1", "SLC7A1", "P30825", dict(K=0.11, R=0.11), 240.0, inward_partition=7.0),
    Carrier("cat2", "SLC7A2", "P52569", dict(K=0.32, R=0.32), 240.0, inward_partition=7.0),
    # l05_lat3 and l08b_lat3_valine, human LAT3 oocyte transport (PMID
    # 12930836), and met_lat4_neutral (PMIDs 15659399 and 30379325).
    # Use a shared illustrative 2 mM low-affinity scale for each paralogue.
    Carrier("lat3", "SLC43A1", "O75387", dict(I=2.0, L=2.0, M=2.0, V=2.0), 120.0),
    Carrier("lat4", "SLC43A2", "Q8N370", dict(F=2.0, I=2.0, L=2.0, M=2.0), 120.0),
    # l08_tat1 borrows ~5 mM from rat TAT1 in Xenopus. Transfer to the
    # three aromatic substrates in the human net facilitation model.
    Carrier("tat1", "SLC16A10", "Q8TF71", dict(F=5.0, W=5.0, Y=5.0), 120.0),
    # l08_snat5, human SN2 His Km 0.6 mM at pH 8 (PMID 11243884).
    # Use this in neutral medium as a borrowed scale, including Gln/Ser,
    # weaker Gly/Ala, and Na-in/H-out coupling (NCBI Gene 92745).
    Carrier("snat5", "SLC38A5", "Q8WUX1", dict(A=2.0, G=2.0, H=0.60, Q=0.60, S=0.60),
            40.0, inward_partition=12.0, ions_in=(1.0, 0.0, -1.0, 0.0)),
    # l08_b0at2, mouse B0AT2 oocyte Kms 0.04–0.20 mM and Na coupling
    # (PMID 16185194). Use a common 0.1 mM for human B0AT2.
    Carrier("b0at2", "SLC6A15", "Q9H2J7", dict(I=0.10, L=0.10, M=0.10, P=0.10, V=0.10),
            120.0, inward_partition=15.0, ions_in=(1.0, 0.0, 0.0, 0.0)),
    # l08_glyt1, human GlyT1b in COS-7 cells (PMID 8183239), 2 Na/Cl
    # and 0.09 mM Gly. The isoform fraction is unresolved.
    Carrier("glyt1", "SLC6A9", "P48067", dict(G=0.09),
            300.0, inward_partition=250.0, ions_in=(2.0, 0.0, 0.0, 1.0)),
    # l08_pat1_gly apical cohort and l08_pat1_beta. Reserve a small
    # illustrative surface fraction of an otherwise lysosomal transporter.
    Carrier("pat1", "SLC36A1", "Q7Z2H8", dict(A=2.0, G=2.0, P=2.0),
            100.0, inward_partition=3.0, surface_fraction=0.1, ions_in=(0.0, 0.0, 1.0, 0.0)),
    # l08_eaat3 and met_eaat3_cysteine. Borrow Glu 0.062 mM from human
    # EAAT3 in COS-7 cells (PMID 7521911), assume reduced Cys 0.10 mM.
    # Three Na and one H enter with substrate, while one K leaves.
    Carrier("eaat3", "SLC1A1", "P43005", dict(C=0.10, E=0.062),
            100.0, inward_partition=20000.0, ions_in=(3.0, -1.0, 1.0, 0.0)),
)

GENES = (CD98, *((carrier.gene, carrier.accession) for carrier in CARRIERS))
LAT1, YLAT2, ASCT1 = 0, 1, 2
Y_CATION = np.array([aa in "KR" for aa in AA])
Y_NEUTRAL = ~Y_CATION


@dataclass(frozen=True)
class AminoTransportFlux:
    charging_correction_fmol_h: np.ndarray
    glutamine_fmol_h: float
    glutamate_fmol_h: float
    physical_fmol_h: np.ndarray
    by_carrier_fmol_h: np.ndarray
    alkali_fmol_h: np.ndarray
    readouts: dict[str, float]


class AminoTransport:
    """Replace the reference overlap of Charging's source with actual transport."""

    def __init__(self, cytosol_pl, fuel_pl, *, reference_u, ref_free_fmol,
                 boundary_in, boundary_out, reference_gln_mM=11.3,
                 reference_glu_mM=22.2, reference_bath_glutamine_mM=2.0,
                 bath_mM=None, reference_fraction=0.40, reference_gln_limit_fmol_h=2.7):
        if not all(math.isfinite(vol) and vol > 0.0 for vol in (cytosol_pl, fuel_pl)):
            raise ValueError("Require positive charging and fuel water volumes")
        if not 0.0 <= reference_fraction <= 1.0:
            raise ValueError("Require reference replacement fraction in [0, 1]")
        reference_concentrations = (reference_gln_mM, reference_glu_mM,
                                    reference_bath_glutamine_mM, reference_gln_limit_fmol_h)
        if not all(math.isfinite(value) and value >= 0.0 for value in reference_concentrations):
            raise ValueError("Require finite nonnegative fuel reference concentrations and limit")
        self.cytosol_pl = cytosol_pl
        self.fuel_pl = fuel_pl
        self.ref_free_fmol = np.asarray(ref_free_fmol, dtype=float).copy()
        boundary_in = np.asarray(boundary_in, dtype=float)
        boundary_out = np.asarray(boundary_out, dtype=float)
        for vector, minimum in ((self.ref_free_fmol, np.finfo(float).tiny),
                                (boundary_in, 0.0), (boundary_out, 0.0)):
            if vector.shape != (len(FREE),) or not np.all(np.isfinite(vector) & (vector >= minimum)):
                raise ValueError("Require finite reference amounts and boundaries in charging.FREE order")
        bath = DMEM_MILLIMOLAR | (bath_mM or {})
        if set(bath) != set(AA) or not all(math.isfinite(value) and value >= 0 for value in bath.values()):
            raise ValueError("Require bath concentrations in mM keyed by modeled amino acid code")
        self.bath_mM = np.array([bath[aa] for aa in AA])

        self.outer_inv_km = np.array([[1.0 / carrier.substrate_km_mM[aa]
                                      if aa in carrier.substrate_km_mM else 0.0 for aa in AA]
                                     for carrier in CARRIERS])
        partitions = np.array([carrier.inward_partition for carrier in CARRIERS])
        self.inner_inv_km = self.outer_inv_km / partitions[:, None]
        self.inner_inv_km[LAT1] *= 0.0226 / 0.87
        self.inner_inv_km[YLAT2] = self.outer_inv_km[YLAT2]
        self.site_fmol_h_per_u = np.array([carrier.surface_fraction * carrier.turnover_h
                                          * cytosol_pl / 1000.0 for carrier in CARRIERS])
        self.surface = np.array([carrier.surface_fraction for carrier in CARRIERS])
        self.ions_in = np.array([carrier.ions_in for carrier in CARRIERS]).T
        ref_cyt = self._cytosolic_mM(self.ref_free_fmol, reference_gln_mM * fuel_pl,
                                    reference_glu_mM * fuel_pl)
        ref_flux, ions = self._fluxes(reference_u, ref_cyt, reference_bath_glutamine_mM)
        ref_total = ref_flux.sum(axis=0)
        modeled_boundary_h = float(np.sum(np.abs(ref_total[FREE_I])))
        allowed_boundary_h = reference_fraction * float(np.sum(boundary_in + boundary_out))
        # One common scale preserves the manifest's relative turnover
        # assumptions and every exchange pair. Fit once at the fed point.
        scale = min(1.0, allowed_boundary_h / modeled_boundary_h) if modeled_boundary_h else 1.0
        if abs(ref_total[GLN]) > reference_gln_limit_fmol_h:
            scale = min(scale, reference_gln_limit_fmol_h / abs(ref_total[GLN]))
        self.scale = scale
        self.reference_alkali_fmol_h = ions[:2] * scale
        ref_total *= scale
        self.reference_glutamine_fmol_h = float(ref_total[GLN])
        self.reference_glutamate_fmol_h = float(ref_total[GLU])
        self.replaced_in_fmol_h = np.minimum(boundary_in, np.maximum(0.0, ref_total[FREE_I]))
        self.replaced_out_fmol_h = np.minimum(boundary_out, np.maximum(0.0, -ref_total[FREE_I]))
        self.residual_in_fmol_h = boundary_in - self.replaced_in_fmol_h
        self.residual_out_fmol_h = boundary_out - self.replaced_out_fmol_h

    def _cytosolic_mM(self, free_fmol, glutamine_fmol, glutamate_fmol):
        concentrations = np.empty(len(AA))
        concentrations[FREE_I] = np.maximum(0.0, free_fmol) / self.cytosol_pl
        concentrations[GLN] = max(0.0, glutamine_fmol) / self.fuel_pl
        concentrations[GLU] = max(0.0, glutamate_fmol) / self.fuel_pl
        return concentrations

    def _fluxes(self, active_u, cyt_mM, bath_glutamine_mM, gradients=None):
        amounts = np.array([max(0.0, active_u.get(carrier.gene, 0.0)) for carrier in CARRIERS])
        # A CD98 chain can support one light carrier only. Partition a
        # limiting delivered CD98 pool proportionally between its two clients.
        demand_u = float(amounts[:YLAT2 + 1] @ self.surface[:YLAT2 + 1])
        cd98_u = 0.5 * max(0.0, active_u.get(CD98[0], 0.0))
        if demand_u > cd98_u:
            amounts[:YLAT2 + 1] *= cd98_u / demand_u
        capacity_fmol_h = self.site_fmol_h_per_u * amounts

        bath = self.bath_mM.copy()
        bath[GLN] = max(0.0, bath_glutamine_mM)
        outer = self.outer_inv_km * bath
        inner = self.inner_inv_km * cyt_mM
        if gradients is not None:
            # Multiply each productive face by the relative activities
            # of the co-transported ions. This retains the original
            # reference rate, reverses with the gradient and prevents
            # export from an empty ion pool. EAAT3 countertransports K.
            na, no, k, ko = gradients
            sodium, potassium = self.ions_in[:2]
            outer *= (no**sodium * k**(-potassium))[:, None]
            inner *= (na**sodium * ko**(-potassium))[:, None]
            outer[YLAT2, Y_NEUTRAL] *= no
            inner[YLAT2, Y_NEUTRAL] *= na
            outer[ASCT1] *= no
            inner[ASCT1] *= na
        outer_total = outer.sum(axis=1)
        inner_total = inner.sum(axis=1)
        rates = (capacity_fmol_h / (1.0 + outer_total + inner_total))[:, None] * (outer - inner)
        # Every LAT1 and ASCT1 exchange delivers one AA for one other AA.
        # These are row and column sums of the competitive outer-product
        # pair matrix and conserve amino acid molecules across both faces.
        for row in (LAT1, ASCT1):
            factor = capacity_fmol_h[row] / ((1.0 + outer_total[row]) * (1.0 + inner_total[row]))
            rates[row] = factor * (outer[row] * inner_total[row] - inner[row] * outer_total[row])

        # y+LAT2 requires at least one cationic substrate. A neutral
        # amino acid moves with one Na as Arg or Lys passes the other way.
        # Cation/cation exchange has zero sodium consumption.
        out_neutral = outer[YLAT2] * Y_NEUTRAL
        in_neutral = inner[YLAT2] * Y_NEUTRAL / CARRIERS[YLAT2].inward_partition
        out_cation = outer[YLAT2] * Y_CATION
        in_cation = inner[YLAT2] * Y_CATION
        factor = capacity_fmol_h[YLAT2] / ((1.0 + outer_total[YLAT2]) * (1.0 + inner_total[YLAT2]))
        neutral_rates = factor * (out_neutral * in_cation.sum() - in_neutral * out_cation.sum())
        cation_rates = factor * (out_cation * (in_cation.sum() + in_neutral.sum())
                                 - in_cation * (out_cation.sum() + out_neutral.sum()))
        rates[YLAT2] = neutral_rates + cation_rates
        ions_fmol_h = self.ions_in @ rates.sum(axis=1)
        ions_fmol_h[0] += neutral_rates.sum()
        return rates, ions_fmol_h

    def flux(self, *, active_u, free_fmol, glutamine_fmol, glutamate_fmol, bath_glutamine_mM,
             gradients=None):
        cyt = self._cytosolic_mM(free_fmol, glutamine_fmol, glutamate_fmol)
        rates, ions = self._fluxes(active_u, cyt, bath_glutamine_mM, gradients)
        rates *= self.scale
        ions *= self.scale
        physical = rates.sum(axis=0)
        out_scale = np.maximum(0.0, free_fmol) / self.ref_free_fmol
        correction = physical[FREE_I] - self.replaced_in_fmol_h + self.replaced_out_fmol_h * out_scale
        return AminoTransportFlux(
            correction, float(physical[GLN]), float(physical[GLU]), physical, rates, ions[:2],
            {"aa_transport_glutamine_fmol_h": float(physical[GLN]),
             "aa_transport_glutamate_fmol_h": float(physical[GLU]),
             "aa_transport_lat1_gln_fmol_h": float(rates[LAT1, GLN]),
             "aa_transport_lat1_leu_fmol_h": float(rates[LAT1, AA_I["L"]]),
             "aa_transport_glutamine_reference_fmol_h": self.reference_glutamine_fmol_h,
             "aa_transport_legacy_in_replaced_fmol_h": float(self.replaced_in_fmol_h.sum()),
             "aa_transport_legacy_out_replaced_fmol_h": float(self.replaced_out_fmol_h @ out_scale),
             **{f"aa_transport_{ion}_in_fmol_h": float(value)
                for ion, value in zip(("na", "k", "h", "cl"), ions, strict=True)},
             **{f"aa_transport_{aa}_fmol_h": float(physical[index])
                for index, aa in enumerate(AA)}})
