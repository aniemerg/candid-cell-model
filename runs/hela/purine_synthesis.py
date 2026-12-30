"""Cytosolic de novo purine synthesis with shared PRPP and IMP.

PRPS and salvage own the existing PRPP and IMP pools. This branch returns
a debit in PRPP, a signed IMP transfer, and AMP only from cleavage of
adenylosuccinate formed from that same IMP. IMPDH and GMPS own the
guanine branch. The cell applies these fluxes to the soluble adenylates
and guanylates that supply its RNA clients.

Rates are fmol per live cell per hour; input enzyme U is expressed as
competent chain equivalents. Cytosolic bicarbonate and formyl loading
are explicit boundaries. GART and ATIC use one finite shared folate
pool. In this scope the boundary absorbs formate delivery and its
activation, including MTHFD1 costs, distinct from the actual glycine
and four ATP consumed on the purine path from PRPP. PPi from PRPP and
Pi from each ligation are reported separately.
"""

from dataclasses import dataclass
from typing import ClassVar

import numpy as np


GENES = (
    ("PPAT", "Q06203"), ("GART", "P22102"), ("PFAS", "O15067"), ("PAICS", "P22234"),
    ("ADSL", "P30566"), ("ATIC", "P31939"), ("ADSS1", "Q8N142"), ("ADSS2", "P30520"),
)
STAGES = (
    "gar_fmol", "fgar_fmol", "fgam_fmol", "air_fmol", "paics_bound_cair_fmol",
    "saicar_fmol", "aicar_fmol", "faicar_fmol", "adenylosuccinate_fmol",
    "formyl_thf_fmol", "thf_fmol",
)
INDEX = {name: i for i, name in enumerate(STAGES)}
# Purine-ribose fragments include groups still present on intermediates.
# Count only the donated carbon of formyl-THF; the folate backbone has
# its own balance. Adenylosuccinate includes the entire incoming Asp.
CARBON = np.array((7, 8, 8, 8, 9, 13, 9, 10, 14, 1, 0))
NITROGEN = np.array((2, 2, 3, 3, 3, 4, 4, 4, 5, 0, 0))


def _saturation(x, km):
    return x / (km + x)


@dataclass(frozen=True)
class PurineSynthesisFlux:
    dstate_h: np.ndarray
    prpp_use_fmol_h: float
    imp_change_fmol_h: float
    amp_formed_fmol_h: float
    gtp_to_gdp_fmol_h: float
    atp_to_adp_fmol_h: float
    glutamine_use_fmol_h: float
    aspartate_use_fmol_h: float
    glycine_use_fmol_h: float
    glutamate_formed_fmol_h: float
    fumarate_formed_fmol_h: float
    ppi_formed_fmol_h: float
    pi_formed_fmol_h: float
    readouts: dict


@dataclass(frozen=True)
class PurineSynthesis:
    stages: ClassVar[tuple[str, ...]] = STAGES
    size: ClassVar[int] = len(STAGES)

    # Human PPAT responds to AMP and GMP and shifts between a large
    # inactive form and a small active form (PMIDs 4348201, 4726295;
    # l10_ppat and l06b_ppat_tetramer). Use one PRPP response that
    # blends unfed and nucleotide-inhibited apparent kinetics (0.14
    # to 0.48 mM PRPP and Hill slopes of 1.1 to 2.7). The two
    # cellular feedback midpoints and accessible AMP fraction are
    # estimates. At high PRPP, capture overcomes the feedback.
    ppat_turnover_h: float = 120.0
    ppat_gln_km_mM: float = 1.6
    ppat_prpp_half_mM: float = 0.14
    ppat_prpp_inhibited_half_mM: float = 0.48
    ppat_amp_scale_mM: float = 0.15
    ppat_gmp_scale_mM: float = 0.05
    accessible_amp_fraction: float = 0.20

    # Human GART has three separate domains (PMC2978367); native
    # l05_shmt1/l06_mthfs/l12_pfas distribute those reactions. A
    # coupled PPAT and GARS entrance assumes rapid capture of labile
    # PRA, with capacity limited by either enzyme. The trifunctional
    # chain is supplied once and its domains each
    # use their own site. Values below are effective cellular rates
    # and half-points unless an assay is specified.
    gars_turnover_h: float = 90.0
    gars_gly_km_mM: float = 0.30
    gars_atp_km_mM: float = 0.20
    gart_formyl_turnover_h: float = 160.0
    gart_gar_km_mM: float = 0.035
    gart_formyl_km_mM: float = 0.020
    pfas_turnover_h: float = 180.0
    pfas_fgar_km_mM: float = 0.020
    pfas_gln_km_mM: float = 0.40
    pfas_atp_km_mM: float = 0.20
    airs_turnover_h: float = 140.0
    airs_fgam_km_mM: float = 0.020
    airs_atp_km_mM: float = 0.20
    atp_adp_inhibition_mM: float = 0.60

    # Bound CAIR channels within octameric human PAICS (PMID
    # 35285625, l10_paics/l06_paics). Track one retained intermediate
    # per occupied chain-equivalent site. Make reverse carboxylation
    # slow, without charging ATP until the Asp ligation.
    paics_carboxylation_h: float = 230.0
    paics_air_km_mM: float = 0.020
    bicarbonate_mM: float = 18.0  # buffered scenario
    paics_bicarbonate_km_mM: float = 5.0
    paics_ligation_h: float = 230.0
    paics_asp_km_mM: float = 0.15
    paics_atp_km_mM: float = 0.20
    cair_reverse_h: float = 15.0
    cair_orphan_release_h: float = 120.0

    # ADSL cleaves SAMP and SAICAR at the same sites. Borrow apparent
    # SAICAR, AICAR and AMP constants from purified human tetramer at
    # pH 7, 25 °C (PMID 8366112). Use effective cleavage rates much
    # lower than purified turnover to absorb cellular accessibility,
    # plus an assumed 5 µM SAMP half-point. Fumarate leaves to its
    # owner; reverse ADSL needs a live fumarate substrate to close.
    adsl_saicar_turnover_h: float = 360.0
    adsl_samp_turnover_h: float = 360.0
    adsl_saicar_km_mM: float = 0.00235
    adsl_samp_km_mM: float = 0.005
    adsl_aicar_ki_mM: float = 0.0113
    adsl_amp_ki_mM: float = 0.0092

    # Human ATIC dimer has an AICAR transformylase and a distinct
    # IMP cyclohydrolase (PMIDs 10985775, 11948179, l10_atic).
    # Effective rates allow intracellular access below saturating
    # recombinant rates. Assume independent saturating contacts.
    atic_formyl_turnover_h: float = 220.0
    atic_aicar_km_mM: float = 0.018
    atic_formyl_km_mM: float = 0.030
    atic_close_turnover_h: float = 220.0
    atic_faicar_km_mM: float = 0.018

    # l10_adss1 and l12_impdh1 use the two ADSS isoforms. Borrow the
    # mouse basic and acidic isoform substrate Kms respectively
    # (PMID 12482871; Kms also tabulated in PMC6136348). Product
    # occupancy of IMP and GTP sites follows PMC1808444; use cellular
    # inhibition scales below as scenarios rather than assay constants.
    adss1_turnover_h: float = 180.0
    adss2_turnover_h: float = 180.0
    adss_amp_ki_mM: float = 0.035
    adss_samp_ki_mM: float = 0.040
    adss_gdp_ki_mM: float = 0.040
    adss_gmp_ki_mM: float = 0.080

    # An open formyl-group donor acts on the same finite THF scaffold
    # for both transformylases. Effective loading and refill rates
    # replaceable in the medium scenario. The reference volume holds
    # 12 µM active donor and 18 µM THF with one carbon per load.
    formyl_initial_mM: float = 0.012
    thf_initial_mM: float = 0.018
    formyl_reload_fmol_h: float = 0.15
    formyl_thf_km_mM: float = 0.004
    folate_refill_h: float = 1.0

    def initial(self, cytosol_pl):
        state = np.zeros(self.size)
        state[-2:] = cytosol_pl * np.array((self.formyl_initial_mM, self.thf_initial_mM))
        return state

    def flux(
        self, state, *, active_u, prpp_fmol, imp_fmol, glutamine_fmol,
        aspartate_fmol, glycine_fmol, atp_mM, adp_mM, amp_mM, gtp_mM, gmp_mM,
        growth_h, cytosol_pl, gdp_mM=0.0, bicarbonate_mM=None, one_carbon_connected=False,
    ):
        positive = np.maximum(0.0, np.asarray(state))
        gar, fgar, fgam, air, _, saicar, aicar, faicar, samp, formyl, thf = positive / cytosol_pl
        prpp, imp, gln, asp, gly = (
            max(0.0, value) / cytosol_pl
            for value in (prpp_fmol, imp_fmol, glutamine_fmol, aspartate_fmol, glycine_fmol)
        )
        atp, adp, amp, gtp, gmp, gdp = (
            max(0.0, value) for value in (atp_mM, adp_mM, amp_mM, gtp_mM, gmp_mM, gdp_mM)
        )
        amp *= self.accessible_amp_fraction
        ppat, gart, pfas, paics, adsl, atic, adss1, adss2 = (
            max(0.0, active_u[gene]) * cytosol_pl / 1000.0 for gene, _ in GENES
        )
        bicarbonate = self.bicarbonate_mM if bicarbonate_mM is None else max(0.0, bicarbonate_mM)

        amp_gmp = amp / self.ppat_amp_scale_mM + gmp / self.ppat_gmp_scale_mM
        feedback = amp_gmp / (1.0 + amp_gmp)
        prpp_km = self.ppat_prpp_half_mM + feedback * (
            self.ppat_prpp_inhibited_half_mM - self.ppat_prpp_half_mM
        )
        prpp_weight = (prpp / prpp_km) ** (1.1 + 1.6 * feedback)
        ppat_input = (ppat * self.ppat_turnover_h * prpp_weight / (1.0 + prpp_weight)
                      * _saturation(gln, self.ppat_gln_km_mM))
        # One ATP acceptor per ligation. The common ADP factor
        # represents effective competition at the nucleotide site.
        atp_competition = 1.0 + adp / self.atp_adp_inhibition_mM
        gars_limit = (gart * self.gars_turnover_h * _saturation(gly, self.gars_gly_km_mM)
                      * _saturation(atp, self.gars_atp_km_mM * atp_competition))
        entry = min(ppat_input, gars_limit)
        gar_formyl = (gart * self.gart_formyl_turnover_h * _saturation(gar, self.gart_gar_km_mM)
                      * _saturation(formyl, self.gart_formyl_km_mM))
        fgar_amidation = (pfas * self.pfas_turnover_h * _saturation(fgar, self.pfas_fgar_km_mM)
                         * _saturation(gln, self.pfas_gln_km_mM)
                         * _saturation(atp, self.pfas_atp_km_mM * atp_competition))
        air_form = (gart * self.airs_turnover_h * _saturation(fgam, self.airs_fgam_km_mM)
                    * _saturation(atp, self.airs_atp_km_mM * atp_competition))

        total_cair = positive[INDEX["paics_bound_cair_fmol"]]
        cair_bound = min(total_cair, paics)
        forward_carboxylation = (
            self.paics_carboxylation_h * (paics - cair_bound) * _saturation(air, self.paics_air_km_mM)
            * _saturation(bicarbonate, self.paics_bicarbonate_km_mM)
        )
        reverse_carboxylation = (self.cair_reverse_h * cair_bound
                                + self.cair_orphan_release_h * (total_cair - cair_bound))
        co2_used = forward_carboxylation - reverse_carboxylation
        saicar_form = (self.paics_ligation_h * cair_bound * _saturation(asp, self.paics_asp_km_mM)
                       * _saturation(atp, self.paics_atp_km_mM * atp_competition))

        # ADSL's two substrates and both nucleotide products compete.
        saicar_weight, samp_weight = saicar / self.adsl_saicar_km_mM, samp / self.adsl_samp_km_mM
        lyase_available = adsl / (1.0 + saicar_weight + samp_weight
                                  + aicar / self.adsl_aicar_ki_mM + amp / self.adsl_amp_ki_mM)
        saicar_split = lyase_available * self.adsl_saicar_turnover_h * saicar_weight
        samp_split = lyase_available * self.adsl_samp_turnover_h * samp_weight
        aicar_formyl = (atic * self.atic_formyl_turnover_h * _saturation(aicar, self.atic_aicar_km_mM)
                        * _saturation(formyl, self.atic_formyl_km_mM))
        imp_form = atic * self.atic_close_turnover_h * _saturation(faicar, self.atic_faicar_km_mM)

        imp_competition = 1.0 + amp / self.adss_amp_ki_mM + samp / self.adss_samp_ki_mM
        gtp_competition = 1.0 + gdp / self.adss_gdp_ki_mM + gmp / self.adss_gmp_ki_mM
        entry1 = (adss1 * self.adss1_turnover_h * _saturation(imp, 0.045 * imp_competition)
                  * _saturation(gtp, 0.012 * gtp_competition) * _saturation(asp, 0.140))
        entry2 = (adss2 * self.adss2_turnover_h * _saturation(imp, 0.012 * imp_competition)
                  * _saturation(gtp, 0.015 * gtp_competition) * _saturation(asp, 0.950))
        samp_form = entry1 + entry2

        formyl_use = gar_formyl + aicar_formyl
        total_folate = float(positive[-2:].sum())
        formyl_reload = add_thf = 0.0
        if not one_carbon_connected:
            formyl_reload = self.formyl_reload_fmol_h * _saturation(thf, self.formyl_thf_km_mM)
            folate_capacity = cytosol_pl * (self.formyl_initial_mM + self.thf_initial_mM)
            add_thf = self.folate_refill_h * max(0.0, folate_capacity - total_folate)
        chemical = np.array((
            entry - gar_formyl, gar_formyl - fgar_amidation, fgar_amidation - air_form,
            air_form - co2_used, co2_used - saicar_form, saicar_form - saicar_split,
            saicar_split - aicar_formyl, aicar_formyl - imp_form, samp_form - samp_split,
            formyl_reload - formyl_use, formyl_use - formyl_reload + add_thf,
        ))
        out = chemical - growth_h * positive
        imp_change = imp_form - samp_form
        gln_use = entry + fgar_amidation
        asp_use = saicar_form + samp_form
        fumarate = saicar_split + samp_split
        atp_use = entry + fgar_amidation + air_form + saicar_form
        # Extend the ledger through both nucleotide pools so phosphate
        # transfers and recycled fumarate cannot create extra ribose or
        # purine atoms. The amidations contribute only amide nitrogen.
        purine_balance = float(chemical[:9].sum()) - entry + imp_change + samp_split
        carbon_balance = (float(CARBON @ chemical) + 10 * (imp_change + samp_split)
                          + 4 * fumarate - 7 * entry - 4 * asp_use - formyl_reload - co2_used)
        nitrogen_balance = (float(NITROGEN @ chemical) + 4 * imp_change + 5 * samp_split
                            - gln_use - entry - asp_use)
        reads = {
            "purine_de_novo_prpp_fmol_h": entry,
            "purine_de_novo_imp_formed_fmol_h": imp_form,
            "purine_de_novo_amp_formed_fmol_h": samp_split,
            "purine_de_novo_adss1_fmol_h": entry1,
            "purine_de_novo_adss2_fmol_h": entry2,
            "purine_de_novo_atic_formyl_fmol_h": aicar_formyl,
            "purine_de_novo_pfas_amidation_fmol_h": fgar_amidation,
            "purine_de_novo_saicar_cleaved_fmol_h": saicar_split,
            "purine_de_novo_net_co2_use_fmol_h": co2_used,
            "purine_de_novo_fumarate_formed_fmol_h": fumarate,
            "purine_de_novo_ppat_feedback_fraction": feedback,
            "purine_de_novo_formyl_boundary_fmol_h": formyl_reload,
            "purine_de_novo_folate_boundary_fmol_h": add_thf,
            "purine_de_novo_total_folate_fmol": total_folate,
            "purine_de_novo_ppi_fmol_h": entry,
            "purine_de_novo_ring_balance_fmol_h": purine_balance,
            "purine_de_novo_carbon_balance_fmol_h": carbon_balance,
            "purine_de_novo_nitrogen_balance_fmol_h": nitrogen_balance,
            "purine_de_novo_folate_balance_fmol_h": float(chemical[-2:].sum()) - add_thf,
        }
        reads.update({f"purine_de_novo_{stage}": float(amount)
                      for stage, amount in zip(STAGES, positive, strict=True)})
        return PurineSynthesisFlux(
            out, entry, imp_change, samp_split, samp_form, atp_use,
            gln_use, asp_use, entry, gln_use, fumarate, entry, atp_use + samp_form, reads,
        )
