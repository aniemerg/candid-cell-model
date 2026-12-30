"""Cytosolic one-carbon allocation to purines and methionine.

THF and 10-formyl-THF are the existing stocks in purine_synthesis.
This module returns their chemical changes while the purine owner
applies their dilution. GART and ATIC return THF to the same pool.
Chromatin owns MTR, SAM, SAH, homocysteine and methionine. Its actual
MTR flux draws methyls from cellular folate or already repaired
methylcobalamin. Repair and oxidation repartition existing MTR chains.

Free formate supply absorbs mitochondrial production and transfer.
Folate replacement absorbs medium uptake and reduction to THF. A
finite set of intracellular folate forms shares that replacement.
NADP/H, Ser, Gly and ATP are read from their current owning pools.
"""

from dataclasses import dataclass
from typing import ClassVar

import numpy as np


GENES = (
    ("SHMT1", "P34896"), ("MTHFD1", "P11586"), ("MTHFR", "P42898"),
    ("MTHFS", "P49914"), ("MTRR", "Q9UBK8"),
)
STAGES = (
    "methylene_thf_fmol", "methenyl_thf_fmol", "methyl_thf_fmol",
    "five_formyl_thf_fmol", "free_formate_fmol",
    "mtr_cobii_partition_fmol", "mtr_sam_methyl_partition_fmol",
)
INDEX = {name: i for i, name in enumerate(STAGES)}
METHYL_THF = INDEX["methyl_thf_fmol"]
MTR_INACTIVE = INDEX["mtr_cobii_partition_fmol"]
MTR_REPAIRED = INDEX["mtr_sam_methyl_partition_fmol"]


def _sat(x, k):
    return x / (x + k)


@dataclass(frozen=True)
class OneCarbonFlux:
    dstate_h: np.ndarray
    thf_change_fmol_h: float
    formyl_thf_change_fmol_h: float
    serine_use_fmol_h: float
    glycine_use_fmol_h: float
    nadph_use_fmol_h: float
    nadph_supply_fmol_h: float
    atp_to_adp_fmol_h: float
    pi_formed_fmol_h: float
    sam_to_sah_fmol_h: float
    readouts: dict


@dataclass(frozen=True)
class OneCarbon:
    stages: ClassVar[tuple[str, ...]] = STAGES
    size: ClassVar[int] = len(STAGES)

    # Replaceable initial cytosolic concentrations. Default total
    # folate includes 12 µM formyl-THF and 18 µM THF in purine_synthesis.
    # The MTR partitions start in their unblocked, ordinary-turnover form.
    folate_reference_mM: float = 0.036
    start_mM: tuple = (0.0006, 0.0004, 0.0040, 0.0010, 0.040, 0.0, 0.0)
    folate_refill_h: float = 1.0
    formate_input_fmol_h: float = 0.075
    formate_export_h: float = 0.50

    # Cytosolic human SHMT1 (l05_shmt1, PMID 30500180). Borrow forward
    # Ser and THF apparent Kms 0.18 and 0.028 mM from recombinant
    # human SHMT1 at 37 °C, HEPES (doi:10.1111/febs.12803). The
    # reverse midpoints, equilibrium quotient and 300/h effective
    # throughput absorb PLP occupancy, folate tail lengths and access.
    shmt_ser_km_mM: float = 0.18
    shmt_thf_km_mM: float = 0.028
    shmt_gly_km_mM: float = 2.5
    shmt_methylene_km_mM: float = 0.003
    shmt_turnover_h: float = 300.0
    shmt_normalized_equilibrium: float = 1.0

    # Human MTHFD1 has the redox and cyclohydrolase activities in
    # its N domain and the ATP-dependent synthetase in its C domain
    # (NCBI Gene 4522, l10_mthfd1/l06_mthfs). Assume solvent-exposed
    # intermediates and one shared N-domain occupancy. These are
    # effective half-points and relative rates, not purified kinetics.
    mthfd_methylene_km_mM: float = 0.006
    mthfd_methenyl_km_mM: float = 0.003
    mthfd_formyl_km_mM: float = 0.010
    mthfd_nadp_km_mM: float = 0.002
    mthfd_nadph_km_mM: float = 0.006
    mthfd_redox_turnover_h: float = 360.0
    mthfd_redox_normalized_equilibrium: float = 1.0
    mthfd_cyclohydrolase_turnover_h: float = 480.0
    mthfd_cyclo_normalized_equilibrium: float = 3.0
    mthfd_ligase_turnover_h: float = 480.0
    mthfd_ligase_thf_km_mM: float = 0.010
    mthfd_ligase_formate_km_mM: float = 0.045
    mthfd_ligase_atp_km_mM: float = 0.18
    mthfd_ligase_adp_ki_mM: float = 0.60

    # SHMT's glycine-dependent methenyl hydrolysis enters a minor
    # storage arm (l10_shmt1_store, PMID 2201683). Glycine is retained.
    # MTHFS reactivates 5-formyl-THF to methenyl-THF with one ATP
    # (l06_mthfs, PMID 16365037). Rates and half-points are estimates.
    shmt_storage_h: float = 4.0
    shmt_storage_methenyl_km_mM: float = 0.004
    mthfs_turnover_h: float = 180.0
    mthfs_storage_km_mM: float = 0.004
    mthfs_atp_km_mM: float = 0.18

    # Human MTHFR full-length measurements give CH2-THF and NADPH
    # apparent Kms near 22 and 30 µM and SAM inhibition near 3 µM
    # (PMID 29891918). Apply to FAD-eligible delivered chains.
    # Use effective 12/s in cells, below recombinant saturation,
    # and assume 25% of measured SAM is accessible to MTHFR.
    mthfr_turnover_h: float = 43200.0
    mthfr_methylene_km_mM: float = 0.022
    mthfr_nadph_km_mM: float = 0.030
    mthfr_sam_ki_mM: float = 0.003
    mthfr_accessible_sam_fraction: float = 0.25

    # Native l10_mtr/l06_mtrr. Oxidative attrition once per ~2000
    # passages (PMC9420401) is a borrowed estimate. MTRR carries
    # NADPH-derived single electrons; account for half an NADPH
    # and one SAM methyl group per repaired B12. Use 2.89 µM NADPH
    # Km from human MTRR (PMID 17892308). Other rates/contacts are
    # effective. Mature MTR loss remains part of the owning pool.
    mtr_methyl_thf_km_mM: float = 0.005
    mtr_oxidation_per_turn: float = 0.0005
    mtrr_nadph_km_mM: float = 0.00289
    mtrr_sam_km_mM: float = 0.005
    mtrr_inactive_km_mM: float = 0.000025
    mtrr_turnover_h: float = 12.0
    mtr_partition_release_h: float = 3.0

    def initial(self, cytosol_pl):
        return cytosol_pl * np.asarray(self.start_mM, dtype=float)

    def _mtr_partition(self, state, active_u, cytosol_pl):
        total = max(0.0, active_u["MTR"]) * cytosol_pl / 1000.0
        inactive = min(total, max(0.0, state[MTR_INACTIVE]))
        ordinary = total - inactive
        repaired = min(ordinary, max(0.0, state[MTR_REPAIRED]))
        folate = max(0.0, state[METHYL_THF]) / cytosol_pl
        folate_available = (ordinary - repaired) * _sat(folate, self.mtr_methyl_thf_km_mM)
        return total, inactive, repaired, folate_available

    def mtr_factor(self, state, *, active_u, cytosol_pl):
        """Gate the existing MTR rate using folate and its repair partition."""
        total, _, repaired, folate_available = self._mtr_partition(state, active_u, cytosol_pl)
        return (repaired + folate_available) / total if total else 0.0

    def flux(
        self, state, *, active_u, thf_fmol, formyl_thf_fmol, serine_fmol,
        glycine_fmol, sam_fmol, atp_mM, adp_mM, nadph_mM, nadp_mM, growth_h,
        cytosol_pl, mtr_fmol_h=0.0, mtr_intrinsic_h=0.018,
        formate_supply_fmol_h=None,
    ):
        x = np.maximum(0.0, np.asarray(state))
        methylene, methenyl, methyl, stored, formate = x[:5] / cytosol_pl
        shared_thf, shared_formyl, serine, glycine, sam = (
            max(0.0, v) / cytosol_pl for v in (thf_fmol, formyl_thf_fmol, serine_fmol, glycine_fmol, sam_fmol)
        )
        atp, adp, nadph, nadp = (max(0.0, v) for v in (atp_mM, adp_mM, nadph_mM, nadp_mM))
        shmt, mthfd, mthfr, mthfs, mtrr = (
            max(0.0, active_u[gene]) * cytosol_pl / 1000.0 for gene, _ in GENES
        )

        s, t = serine / self.shmt_ser_km_mM, shared_thf / self.shmt_thf_km_mM
        g, ch2 = glycine / self.shmt_gly_km_mM, methylene / self.shmt_methylene_km_mM
        shmt_forward, shmt_reverse = s * t, g * ch2
        storage_weight = _sat(glycine, self.shmt_gly_km_mM) * methenyl / self.shmt_storage_methenyl_km_mM
        shmt_eligible = shmt / (1.0 + s + t + g + ch2 + shmt_forward + shmt_reverse + storage_weight)
        ser_gly = shmt_eligible * self.shmt_turnover_h * (
            shmt_forward - shmt_reverse / self.shmt_normalized_equilibrium
        )
        store_5formyl = shmt_eligible * self.shmt_storage_h * storage_weight
        recover_5formyl = (mthfs * self.mthfs_turnover_h * _sat(stored, self.mthfs_storage_km_mM)
                          * _sat(atp, self.mthfs_atp_km_mM))

        methylene_activity = methylene / self.mthfd_methylene_km_mM
        methenyl_activity = methenyl / self.mthfd_methenyl_km_mM
        formyl_activity = shared_formyl / self.mthfd_formyl_km_mM
        redox_forward = methylene_activity * nadp / self.mthfd_nadp_km_mM
        redox_reverse = methenyl_activity * nadph / self.mthfd_nadph_km_mM
        n_domain = mthfd / (
            1.0 + methylene_activity + methenyl_activity + formyl_activity + redox_forward + redox_reverse
        )
        oxidize = n_domain * self.mthfd_redox_turnover_h * (
            redox_forward - redox_reverse / self.mthfd_redox_normalized_equilibrium
        )
        hydrate = n_domain * self.mthfd_cyclohydrolase_turnover_h * (
            methenyl_activity - formyl_activity / self.mthfd_cyclo_normalized_equilibrium
        )
        load = (mthfd * self.mthfd_ligase_turnover_h * _sat(shared_thf, self.mthfd_ligase_thf_km_mM)
                * _sat(formate, self.mthfd_ligase_formate_km_mM)
                * _sat(atp, self.mthfd_ligase_atp_km_mM * (1.0 + adp / self.mthfd_ligase_adp_ki_mM)))

        methylate = (mthfr * self.mthfr_turnover_h * _sat(methylene, self.mthfr_methylene_km_mM)
                     * _sat(nadph, self.mthfr_nadph_km_mM)
                     / (1.0 + sam * self.mthfr_accessible_sam_fraction / self.mthfr_sam_ki_mM))
        _, inactive, repaired, folate_available = self._mtr_partition(x, active_u, cytosol_pl)
        ready = repaired + folate_available
        realized_mtr = max(0.0, mtr_fmol_h) if ready else 0.0
        rescue_methyl = realized_mtr * repaired / ready if ready else 0.0
        folate_methyl = realized_mtr - rescue_methyl
        reactivate = (mtrr * self.mtrr_turnover_h * _sat(inactive / cytosol_pl, self.mtrr_inactive_km_mM)
                      * _sat(nadph, self.mtrr_nadph_km_mM) * _sat(sam, self.mtrr_sam_km_mM))
        damage = self.mtr_oxidation_per_turn * realized_mtr
        retire = max(0.0, mtr_intrinsic_h)
        inactive_loss = retire * x[MTR_INACTIVE] + self.mtr_partition_release_h * (x[MTR_INACTIVE] - inactive)
        repaired_loss = retire * x[MTR_REPAIRED] + self.mtr_partition_release_h * (x[MTR_REPAIRED] - repaired)

        formate_in = self.formate_input_fmol_h if formate_supply_fmol_h is None else max(0.0, formate_supply_fmol_h)
        formate_out = self.formate_export_h * x[4]
        folate_total = float(x[:4].sum()) + (shared_thf + shared_formyl) * cytosol_pl
        folate_in = self.folate_refill_h * max(0.0, self.folate_reference_mM * cytosol_pl - folate_total)
        thf_change = -ser_gly - load + folate_methyl + folate_in
        formyl_change = hydrate + load
        chemical = np.array((
            ser_gly - oxidize - methylate,
            oxidize - hydrate - store_5formyl + recover_5formyl,
            methylate - folate_methyl,
            store_5formyl - recover_5formyl,
            formate_in - load - formate_out,
            damage - reactivate - inactive_loss,
            reactivate - rescue_methyl - repaired_loss,
        ))
        out = chemical - growth_h * x
        nadph_use = max(0.0, -oxidize) + methylate + 0.5 * reactivate
        nadph_supply = max(0.0, oxidize)
        atp_used = load + recover_5formyl
        folate_balance = float(chemical[:4].sum()) + thf_change + formyl_change - folate_in
        # Follow the one-carbon units in loaded folates, free formate
        # and methylcobalamin up to transfer. Include the repaired
        # methyl lost with an MTR chain and excluding scaffold THF.
        donor_change = float(chemical[:5].sum()) + formyl_change + chemical[MTR_REPAIRED]
        carbon_balance = (donor_change + realized_mtr + repaired_loss + formate_out
                          - ser_gly - formate_in - reactivate)
        reads = {
            **{f"one_carbon_{stage}": float(amount) for stage, amount in zip(STAGES, x, strict=True)},
            "one_carbon_shmt_serine_to_glycine_fmol_h": ser_gly,
            "one_carbon_mthfd1_nadph_net_fmol_h": oxidize,
            "one_carbon_mthfd1_cyclohydrolase_fmol_h": hydrate,
            "one_carbon_mthfd1_formate_load_fmol_h": load,
            "one_carbon_mthfr_fmol_h": methylate,
            "one_carbon_mthfs_fmol_h": recover_5formyl,
            "one_carbon_mtr_from_folate_fmol_h": folate_methyl,
            "one_carbon_mtr_from_sam_fmol_h": rescue_methyl,
            "one_carbon_mtrr_repair_fmol_h": reactivate,
            "one_carbon_formate_input_fmol_h": formate_in,
            "one_carbon_formate_export_fmol_h": formate_out,
            "one_carbon_total_folate_fmol": folate_total,
            "one_carbon_folate_boundary_fmol_h": folate_in,
            "one_carbon_folate_balance_fmol_h": folate_balance,
            "one_carbon_methyl_carbon_balance_fmol_h": carbon_balance,
        }
        return OneCarbonFlux(
            out, thf_change, formyl_change, ser_gly, -ser_gly,
            nadph_use, nadph_supply, atp_used, atp_used, reactivate, reads,
        )
