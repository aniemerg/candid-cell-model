"""Cytosolic glutathione, peroxide clearance, and thioredoxin in HeLa.

The cell supplies delivered chain equivalents, free amino acids, ATP
and free NADPH. This module returns the corresponding debits. GSR and
TXNRD1 each oxidize one NADPH per reducing equivalent delivered. The
pentose pathway maintains the shared NADPH/NADP pool. GPX1 and GPX4
oxidize two GSH per peroxide; their product, GSSG, is GSR's substrate.

Aqueous peroxide has a fast, algebraic balance between incoming oxidant,
GPX1, catalase, peroxiredoxin, and an escape boundary. Lipid
hydroperoxide has its own finite substrate stock. The two oxidant inputs
represent the accessible fractions of unresolved metabolic and external
sources. Matrix and ER thiols, bulk redox signaling, and direct respiration
oxygen costs remain outside this cytosolic scope.
"""

from dataclasses import dataclass
import math

import numpy as np


GENES = (
    ("GCLC", "P48506"), ("GCLM", "P48507"), ("GSS", "P48637"),
    ("GSR", "P00390"), ("GPX1", "P07203"), ("GPX4", "P36969"),
    ("CAT", "P04040"), ("PRDX1", "Q06830"), ("PRDX2", "P32119"),
    ("TXN", "P10599"), ("TXNRD1", "Q16881"),
)
STAGES = (
    "gamma_glutamylcysteine_fmol", "gsh_fmol", "gssg_fmol",
    "lipid_hydroperoxide_fmol",
)
INDEX = {stage: i for i, stage in enumerate(STAGES)}


def _saturation(x, km):
    return x / (x + km)


def _bound(a, b, kd):
    """Rapid 1:1 equilibrium with finite catalytic and modifier chains."""
    return 2 * a * b / (a + b + kd + math.sqrt((a - b) ** 2 + kd * (2 * (a + b) + kd)))


def _ping_pong(oxidant_mM, gsh_mM, oxidative_per_mM_s, reductive_per_mM_s):
    """Per-site s^-1 and derivative with respect to oxidant in mM."""
    oxidation = oxidative_per_mM_s * oxidant_mM
    reduction = reductive_per_mM_s * gsh_mM
    total = oxidation + reduction
    if total <= 0.0:
        return 0.0, 0.0
    reduced_fraction = reduction / total
    return oxidation * reduced_fraction, oxidative_per_mM_s * reduced_fraction**2


def _steady_peroxide(source, linear, enzyme_max, half):
    """Solve source = linear*[H2O2] + V*[H2O2]/(half+[H2O2])."""
    if source <= 0.0 or enzyme_max <= 0.0:
        return source / linear
    b = linear * half + enzyme_max - source
    root = math.sqrt(b * b + 4 * linear * source * half)
    if b >= 0.0:
        return 2 * source * half / (root + b)
    return (root - b) / (2 * linear)


@dataclass(frozen=True)
class GlutathioneFlux:
    dstate_h: np.ndarray
    cysteine_use_fmol_h: float
    glycine_use_fmol_h: float
    glutamate_use_fmol_h: float
    atp_to_adp_fmol_h: float
    nadph_to_nadp_fmol_h: float
    readouts: dict


@dataclass(frozen=True)
class Glutathione:
    stages = STAGES
    size = len(STAGES)

    # Live HeLa 5.0 mM by RT-AM imaging before external peroxide
    # (doi:10.1038/ncomms16087, Fig. 4), and 4.25 mM with QG-S
    # (doi:10.1016/j.aca.2022.339957). Choose 4 mM as a reference
    # cytosolic scenario. The other starting concentrations are estimates.
    initial_gsh_mM: float = 4.0
    initial_gamma_gc_mM: float = 0.005
    initial_gssg_mM: float = 0.001
    initial_lipid_peroxide_mM: float = 0.0002

    # RHEA:13286, l06_cth and l10_gclm. Recombinant human GCLC catalyzes
    # alone; GCLM enhances activity and alleviates GSH inhibition
    # (PMID 9637733, aminobutyrate assay). Lower holoenzyme Glu and ATP
    # midpoints follow PMID 17517378 qualitatively. The numbers are
    # cellular estimates in the range of erythrocyte apparent scales
    # (PMC2911318, Table 1) and HepG2/C3A Cys (PMC1383676).
    # High HeLa GCLM abundance allows holoenzyme formation but does
    # not create new catalytic chains. The equilibrium scale is in µM.
    gcl_kd_uM: float = 0.05
    gcl_cys_km_mM: float = 0.15
    gcl_holo_glu_km_mM: float = 1.0
    gcl_holo_atp_km_mM: float = 0.25
    gcl_monomer_glu_km_mM: float = 2.2
    gcl_monomer_atp_km_mM: float = 0.43
    gcl_monomer_kcat_s: float = 1.5
    gcl_holo_kcat_s: float = 6.0
    gcl_monomer_gsh_ki_mM: float = 0.35
    gcl_holo_gsh_ki_mM: float = 0.70

    # Borrow apparent 63 and 164 µM γ-glutamyl substrate scales from
    # recombinant human GSS with γ-glutamyl-α-aminobutyrate, PMID 11708780.
    # Two sites of the dimer are represented by equal effective weights
    # on its chain equivalents. Published ATP and Gly half-points use
    # the same preparation. The 3/s effective turnover is an estimate.
    gss_gc_fast_mM: float = 0.063
    gss_gc_slow_mM: float = 0.164
    gss_atp_km_mM: float = 0.248
    gss_gly_km_mM: float = 0.452
    gss_kcat_s: float = 3.0

    # Cytosolic GSR is a homodimer, one catalytic site per chain
    # equivalent, with FAD retained. NADPH and GSSG apparent Kms from
    # purified human erythrocyte GSR at 37 °C, pH 7.4 (l06_gsr,
    # PMID 9631513). Borrow effective 5/s from PMC13622087, Table 3
    # human myocyte model, as an accessible-cellular-turnover scenario.
    gsr_nadph_km_mM: float = 0.018
    gsr_gssg_km_mM: float = 0.072
    gsr_kcat_s: float = 5.0

    # Low-peroxide chemistry. GPX1 k1 near 2.1e7 M^-1 s^-1 as reviewed
    # with human erythrocyte data (doi:10.3390/antiox12051012).
    # Use 1e4 M^-1 s^-1 for its composite GSH regeneration, an estimate.
    # GPX4 k1/k2' for phosphatidylcholine hydroperoxide at 37 °C from
    # Sec-containing recombinant human GPX4 (PMC8326192 Table 4).
    # Divide each M^-1 constant by 1000 to use mM in the rate law.
    gpx1_peroxide_per_mM_s: float = 2.1e4
    gpx1_gsh_per_mM_s: float = 10.0
    gpx4_peroxide_per_mM_s: float = 5.28e3
    gpx4_gsh_per_mM_s: float = 2.86
    # Partition these enzymes between the available substrates and
    # other compartments or substrate pools. Include Sec and heme
    # eligibility in these assumed fractions. CAT access is across
    # the peroxisomal boundary, with no net NADPH spent by catalase.
    gpx1_accessible_fraction: float = 0.75
    gpx4_lipid_accessible_fraction: float = 0.05
    cat_accessible_fraction: float = 0.30
    cat_peroxide_per_mM_s: float = 1.0e4  # 1e7 M^-1 s^-1, PMC2818700
    prdx_peroxide_per_mM_s: float = 1.3e4  # 1.3e7 M^-1 s^-1, Prx II, PMC2875961
    # Human erythrocyte PRDX2 on human TXN, 2.4 µM, doi:10.3390/antiox12051012.
    # Placental human TXNRD1 NADPH Km 18 µM and E. coli Trx Km 25 µM
    # (PMID 9685351). Use a lower effective 0.6/s for native dimer,
    # consistent in scale with in-vitro human TrxR1–Trx kinetics
    # (doi:10.1038/ncomms1382). The rate ceiling accounts for TXN
    # cycling in the shared path instead of creating a source of TXN.
    prdx_txn_km_mM: float = 0.0024
    txnrd1_txn_km_mM: float = 0.025
    txnrd1_nadph_km_mM: float = 0.018
    txnrd1_kcat_s: float = 0.60

    # Replaceable source and escape scenarios. These represent
    # accessible basal loads, not a measured HeLa production flux.
    # Units mM/h times cytosol pL yield fmol/cell/h.
    basal_aqueous_peroxide_mM_h: float = 0.25
    basal_lipid_peroxide_mM_h: float = 0.04
    aqueous_escape_h: float = 360.0
    lipid_other_loss_h: float = 8.0
    # Effective net export/conjugation losses are distinct from dilution
    # and from reversible GSH oxidation. MCF7 tracer turnover at about
    # 0.6 mM/h and 6 mM GSH (PMC4446824); HeLa estimates below leave
    # unmodeled conjugate, export and hydrolysis products outside.
    gsh_other_loss_h: float = 0.07
    gssg_other_loss_h: float = 0.1

    def initial(self, cytosol_pl):
        """Whole cytosolic reduced/oxidized amounts in fmol per live cell."""
        return cytosol_pl * np.array([
            self.initial_gamma_gc_mM, self.initial_gsh_mM,
            self.initial_gssg_mM, self.initial_lipid_peroxide_mM,
        ])

    def _aqueous(self, sites, gsh, nadph, source, volume):
        # Amounts are in fmol, slopes are fmol/(mM h). Water buffered.
        escape = self.aqueous_escape_h * volume
        cat = (3600 * self.cat_peroxide_per_mM_s * self.cat_accessible_fraction
               * sites["CAT"])
        txn = sites["TXN"] / volume
        prdx = (3600 * self.prdx_peroxide_per_mM_s * (sites["PRDX1"] + sites["PRDX2"])
                * _saturation(txn, self.prdx_txn_km_mM))
        txnrd = (1800 * self.txnrd1_kcat_s * sites["TXNRD1"]
                 * _saturation(nadph, self.txnrd1_nadph_km_mM)
                 * _saturation(txn, self.txnrd1_txn_km_mM))
        regen = self.gpx1_gsh_per_mM_s * gsh
        gpx_max = 3600 * self.gpx1_accessible_fraction * sites["GPX1"] * regen
        gpx_half = regen / self.gpx1_peroxide_per_mM_s
        peroxide = _steady_peroxide(source, escape + cat + prdx, gpx_max, gpx_half)
        prdx_flow = prdx * peroxide
        if prdx_flow > txnrd:
            # Cap the pathway at current TXNRD1 delivery, then partition
            # the remaining oxidant across the same alternative sinks.
            prdx_flow = txnrd
            peroxide = _steady_peroxide(source - prdx_flow, escape + cat, gpx_max, gpx_half)
        gpx_flow = gpx_max * _saturation(peroxide, gpx_half) if gpx_max > 0.0 else 0.0
        return peroxide, gpx_flow, prdx_flow, cat * peroxide, escape * peroxide

    def flux(self, state, *, active_u, cysteine_fmol, glycine_fmol,
             glutamate_fmol, atp_mM, nadph_mM, growth_h, cytosol_pl,
             oxidant_scale=1.0, aqueous_add_fmol_h=0.0, lipid_add_fmol_h=0.0):
        """Return realized reaction rates in fmol per live cell per hour."""
        x = np.maximum(0.0, np.asarray(state))
        gc, gsh, gssg, lipid = x / cytosol_pl
        cys, gly, glu = np.maximum(0.0, [cysteine_fmol, glycine_fmol, glutamate_fmol]) / cytosol_pl
        atp, nadph = max(0.0, atp_mM), max(0.0, nadph_mM)
        # 1 U = 1 µM at the HeLa reference volume. The shared volume
        # and Context.copies_per_u use this same conversion.
        sites = {gene: max(0.0, active_u[gene]) * cytosol_pl / 1000 for gene, _ in GENES}
        holo = _bound(sites["GCLC"], sites["GCLM"], self.gcl_kd_uM * cytosol_pl / 1000)
        monomer = sites["GCLC"] - holo
        holo_s = (self.gcl_holo_kcat_s * holo * _saturation(self.gcl_holo_gsh_ki_mM, gsh)
                  * _saturation(glu, self.gcl_holo_glu_km_mM)
                  * _saturation(atp, self.gcl_holo_atp_km_mM))
        monomer_s = (self.gcl_monomer_kcat_s * monomer * _saturation(self.gcl_monomer_gsh_ki_mM, gsh)
                     * _saturation(glu, self.gcl_monomer_glu_km_mM)
                     * _saturation(atp, self.gcl_monomer_atp_km_mM))
        v_gcl = 3600 * (holo_s + monomer_s) * _saturation(cys, self.gcl_cys_km_mM)
        gss_gc = 0.5 * (_saturation(gc, self.gss_gc_fast_mM) + _saturation(gc, self.gss_gc_slow_mM))
        v_gss = (3600 * self.gss_kcat_s * sites["GSS"] * gss_gc
                 * _saturation(atp, self.gss_atp_km_mM) * _saturation(gly, self.gss_gly_km_mM))
        v_gsr = (3600 * self.gsr_kcat_s * sites["GSR"] * _saturation(gssg, self.gsr_gssg_km_mM)
                 * _saturation(nadph, self.gsr_nadph_km_mM))

        scale = max(0.0, oxidant_scale)
        aqueous_in = scale * self.basal_aqueous_peroxide_mM_h * cytosol_pl + max(0.0, aqueous_add_fmol_h)
        lipid_in = scale * self.basal_lipid_peroxide_mM_h * cytosol_pl + max(0.0, lipid_add_fmol_h)
        peroxide, v_gpx1, v_prdx, v_cat, peroxide_escape = self._aqueous(
            sites, gsh, nadph, aqueous_in, cytosol_pl
        )
        lipid_s, _ = _ping_pong(lipid, gsh, self.gpx4_peroxide_per_mM_s, self.gpx4_gsh_per_mM_s)
        v_gpx4 = 3600 * self.gpx4_lipid_accessible_fraction * sites["GPX4"] * lipid_s
        oxidized = v_gpx1 + v_gpx4
        gsh_loss = self.gsh_other_loss_h * x[1]
        gssg_loss = self.gssg_other_loss_h * x[2]
        lipid_loss = self.lipid_other_loss_h * x[3]
        out = np.array([
            v_gcl - v_gss,
            v_gss + 2 * (v_gsr - oxidized) - gsh_loss,
            oxidized - v_gsr - gssg_loss,
            lipid_in - v_gpx4 - lipid_loss,
        ]) - growth_h * x
        thiol_total = float(x[0] + x[1] + 2 * x[2])
        sulfur_residual = (out[0] + out[1] + 2 * out[2] + growth_h * thiol_total
                           - v_gcl + gsh_loss + 2 * gssg_loss)
        atp_used = v_gcl + v_gss
        nadph_used = v_gsr + v_prdx
        readouts = {
            "glutathione_gsh_mM": gsh,
            "glutathione_gssg_mM": gssg,
            "glutathione_gamma_gc_mM": gc,
            "glutathione_total_sulfur_fmol": thiol_total,
            "glutathione_sulfur_balance_fmol_h": sulfur_residual,
            "glutathione_gclc_gclm_holo_fmol": holo,
            "glutathione_gcl_synthesis_fmol_h": v_gcl,
            "glutathione_gss_synthesis_fmol_h": v_gss,
            "glutathione_gsr_fmol_h": v_gsr,
            "glutathione_catalase_h2o2_fmol_h": v_cat,
            "glutathione_catalase_o2_release_fmol_h": v_cat / 2.0,
            "glutathione_gpx1_fmol_h": v_gpx1,
            "glutathione_gpx4_fmol_h": v_gpx4,
            "glutathione_prdx_txn_fmol_h": v_prdx,
            "glutathione_h2o2_nM": 1e6 * peroxide,
            "glutathione_h2o2_input_fmol_h": aqueous_in,
            "glutathione_h2o2_escape_fmol_h": peroxide_escape,
            "glutathione_h2o2_balance_fmol_h": aqueous_in - v_gpx1 - v_prdx - v_cat - peroxide_escape,
            "glutathione_lipid_peroxide_mM": lipid,
            "glutathione_lipid_peroxide_input_fmol_h": lipid_in,
            "glutathione_lipid_peroxide_other_loss_fmol_h": lipid_loss,
            "glutathione_gsh_other_loss_fmol_h": gsh_loss,
            "glutathione_gssg_other_loss_fmol_h": gssg_loss,
            "glutathione_atp_to_adp_fmol_h": atp_used,
            "glutathione_nadph_to_nadp_fmol_h": nadph_used,
        }
        return GlutathioneFlux(out, v_gcl, v_gss, v_gcl, atp_used, nadph_used, readouts)

    def fast_diagonal_h(self, state, *, active_u, glycine_fmol, atp_mM,
                        nadph_mM, growth_h, cytosol_pl):
        """Exact diagonals for γ-GC, GSSG and lipid peroxide, in stage order."""
        gc, gsh, gssg, lipid = np.maximum(0.0, np.asarray(state)) / cytosol_pl
        gss_prefactor = (3.6 * max(0.0, active_u["GSS"]) * self.gss_kcat_s
                         * _saturation(max(0.0, atp_mM), self.gss_atp_km_mM)
                         * _saturation(max(0.0, glycine_fmol) / cytosol_pl, self.gss_gly_km_mM))
        gc_diag = -gss_prefactor * 0.5 * (
            self.gss_gc_fast_mM / (gc + self.gss_gc_fast_mM)**2
            + self.gss_gc_slow_mM / (gc + self.gss_gc_slow_mM)**2
        )
        gssg_diag = (-self.gssg_other_loss_h - 3.6 * max(0.0, active_u["GSR"]) * self.gsr_kcat_s
                     * _saturation(max(0.0, nadph_mM), self.gsr_nadph_km_mM)
                     * self.gsr_gssg_km_mM / (gssg + self.gsr_gssg_km_mM)**2)
        _, lipid_slope = _ping_pong(lipid, gsh, self.gpx4_peroxide_per_mM_s, self.gpx4_gsh_per_mM_s)
        lipid_diag = (-self.lipid_other_loss_h - 3.6 * self.gpx4_lipid_accessible_fraction
                      * max(0.0, active_u["GPX4"]) * lipid_slope)
        return np.array([gc_diag, -self.gsh_other_loss_h, gssg_diag, lipid_diag]) - growth_h
