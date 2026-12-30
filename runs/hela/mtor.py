"""Live nutrient sensing through Rag/Rheb, mTORC1 and 4E-BP in HeLa.

RagA/B and RagC nucleotide occupancies are two marginals of one live
Ragulator-limited dimer pool. Rheb is a separate lysosomal subset of its
parent chain stock. mTORC1 switches between soluble and Rag-recruited
forms and requires GTP-Rheb for catalysis. The hyperphosphorylated 4E-BP
subset no longer contributes to the cap repressor supplied to Factors.
Factors retains the single eIF4E binding calculation.
"""

from dataclasses import dataclass, fields
import math

import numpy as np


GENES = (
    ("RRAGA", "Q7L523"), ("RRAGB", "Q5VZM2"), ("RRAGC", "Q9HB90"),
    ("LAMTOR1", "Q6IAA8"), ("LAMTOR2", "Q9Y2Q5"), ("LAMTOR3", "Q9UHA4"),
    ("LAMTOR4", "Q0VGL1"), ("LAMTOR5", "O43504"), ("SLC38A9", "Q8NBW4"),
    ("FLCN", "Q8NFG4"), ("FNIP1", "Q8TF40"), ("FNIP2", "Q9P278"),
    ("DEPDC5", "O75140"), ("NPRL2", "Q8WTW4"), ("NPRL3", "Q12980"),
    ("MIOS", "Q9NXC5"), ("WDR24", "Q96S15"), ("WDR59", "Q6PJI9"),
    ("SEC13", "P55735"), ("SEH1L", "Q96EE3"), ("SESN1", "Q9Y6P5"), ("SESN2", "P58004"),
    ("SZT2", "Q5T011"), ("KPTN", "Q9Y664"), ("ITFG2", "Q969R8"), ("KICS2", "Q96MD2"),
    ("RHEB", "Q15382"), ("TSC1", "Q92574"), ("TSC2", "P49815"), ("TBC1D7", "Q9P0N9"),
    ("MTOR", "P42345"), ("RPTOR", "Q8N122"), ("MLST8", "Q9BVC4"), ("PPM1G", "O15355"),
    ("EIF4EBP1", "Q13541"), ("EIF4EBP2", "Q13542"),
)
BP = ("EIF4EBP1", "EIF4EBP2")
RAG_A_GTP, RAG_C_GTP, RHEB_GTP, MTOR_RECRUITED = range(4)
PRIMED = slice(4, 6)
HYPER = slice(6, 8)
STAGES = ("rag_ab_gtp_u", "rag_c_gtp_u", "rheb_gtp_u", "mtorc1_recruited_u",
          "eif4ebp1_primed_u", "eif4ebp2_primed_u", "eif4ebp1_hyper_u", "eif4ebp2_hyper_u")


@dataclass(frozen=True)
class Parameters:
    # Native l06_gator, l11_rragc, l08_ragulator_ragc, l09_rheb and
    # l10_slc38a9_raga, expressed in the illustrative HeLa U and h.
    reload_h: float = 2.4
    rag_ab_basal_h: float = 0.12
    gator1_per_u_h: float = 2400.0
    folliculin_per_u_h: float = 120.0
    ragulator_per_u_h: float = 10.0
    slc38a9_per_u_h: float = 60.0
    rheb_basal_h: float = 0.30
    tsc_per_u_h: float = 120.0
    rheb_lysosomal_fraction: float = 0.25
    recruit_per_u_h: float = 100.0
    release_h: float = 1.2
    rheb_half_u: float = 0.05
    gtp_half_mM: float = 0.10
    gdp_half_mM: float = 0.03
    atp_half_mM: float = 0.10
    # Wolfson et al. PMID 26449471 and Gu et al. PMID 29123071.
    sestrin_leucine_half_mM: float = 0.020
    samtor_half_mM: float = 0.007
    # Effective fraction of actual lysosome-localized GATOR1 that an
    # apo-SAMTOR boundary can relieve from GATOR2 inhibition. SAMTOR has
    # a HeLa transcript but lacks an exact frozen protein input.
    samtor_gap_fraction: float = 0.65
    sestrin_dock_kd_u: float = 0.002
    gator2_inhibition_half_u: float = 0.002
    # Fractional allocation of subunits also used by nuclear pores and
    # the COPII coat. Native GATOR2 and KICSTOR retain distinct rosters.
    gator2_sec13_fraction: float = 0.02
    gator2_seh1l_fraction: float = 0.10
    lysosomal_arg_fraction: float = 0.25
    lysosomal_arg_half_mM: float = 0.10
    # l10_ppm1g. One PPM1G substrate site at the fed Mg reference.
    # The 4E-BP2 response is a paralogue transfer of the BP1 mechanism.
    ppm1g_turnover_h: float = 0.70
    ppm1g_half_u: float = 0.50
    bp_site_half_u: float = 0.50
    p_repartition_h: float = 8.0

    def __post_init__(self):
        values = (getattr(self, field.name) for field in fields(self))
        if not all(math.isfinite(value) and value >= 0.0 for value in values):
            raise ValueError("Require finite nonnegative mTOR parameters")
        fractions = (self.rheb_lysosomal_fraction, self.samtor_gap_fraction,
                     self.gator2_sec13_fraction, self.gator2_seh1l_fraction, self.lysosomal_arg_fraction)
        positive = (self.rheb_half_u, self.gtp_half_mM, self.gdp_half_mM, self.atp_half_mM,
                    self.sestrin_leucine_half_mM, self.samtor_half_mM, self.sestrin_dock_kd_u,
                    self.gator2_inhibition_half_u, self.lysosomal_arg_half_mM, self.ppm1g_half_u, self.bp_site_half_u)
        if max(fractions) > 1.0 or min(positive) <= 0.0:
            raise ValueError("Require physical fractions and positive mTOR occupancy scales")


@dataclass(frozen=True)
class MTORFlux:
    dstate_h: np.ndarray
    repressor_u: float
    mtorc1_active_u: float
    atp_to_adp_fmol_h: float
    gtp_to_gdp_fmol_h: float
    phosphate_released_fmol_h: float
    readouts: dict[str, float]


def _sat(value, half):
    return value / (half + value)


def _bound(first, second, kd):
    total = first + second + kd
    root = math.sqrt((first - second) ** 2 + kd * (2 * (first + second) + kd))
    return 2.0 * first * second / (total + root)


class MTOR:
    stages = STAGES
    size = len(STAGES)

    def __init__(self, program, *, reference_u, reference_atp_mM, reference_gtp_mM,
                 reference_gdp_mM, reference_sam_mM=0.05, reference_leucine_mM=0.5,
                 reference_arginine_mM=0.5, repressor_fraction=0.25, parameters=Parameters()):
        self.p = parameters
        self.fmol_per_u = program.c.cytosol_pl / 1000.0
        self._ref_growth = program.c.growth
        self._intrinsic = program.intrinsic
        self._indices = {gene: program.names.index(gene) for gene, _ in GENES}
        reference_concentrations = (reference_atp_mM, reference_gtp_mM, reference_gdp_mM,
                                    reference_sam_mM, reference_leucine_mM, reference_arginine_mM)
        if not all(math.isfinite(value) and value >= 0.0 for value in reference_concentrations):
            raise ValueError("Require finite nonnegative mTOR reference nutrients")
        if not 0.0 < repressor_fraction <= 1.0:
            raise ValueError("Require a positive reference 4E-BP repressor fraction at most one")
        self.reference_u = {gene: max(0.0, float(reference_u.get(gene, 0.0))) for gene, _ in GENES}
        c = self.reference_u
        loss, bp_loss = self._loss(c, None)
        totals = self._totals(c)
        on, off, hydrolysis, _ = self._switch(
            c, reference_gtp_mM, reference_gdp_mM, reference_leucine_mM,
            reference_arginine_mM, reference_sam_mM, None,
        )
        switch_loss = loss + self._ref_growth
        nucleotide = totals[:3] * np.divide(on, on + off + switch_loss[:3], out=np.zeros(3),
                                            where=on + off + switch_loss[:3] > 0)
        recruitment = self._recruitment(nucleotide, totals[0])
        recruit_rate = recruitment + self.p.release_h + switch_loss[3]
        bound = totals[3] * recruitment / recruit_rate if recruit_rate > 0.0 else 0.0
        active = bound * _sat(nucleotide[RHEB_GTP], self.p.rheb_half_u)
        bp_total = self._bp(c)
        # Preserve the earlier Factors cap prior exactly. Primed 4E-BP
        # remains competent; give half of the competent subset that form.
        primed = 0.5 * repressor_fraction * bp_total
        hydro = (1.0 - repressor_fraction) * bp_total
        self._initial = np.r_[nucleotide, bound, primed, hydro]

        # Calibrate apparent writer capacities once, at the fed reference.
        # Keep the supported phosphatase and parent loss as real routes;
        # each pair of installed sites costs two ATP. The common substrate
        # denominator limits one active kinase shared across all four legs.
        erase1, erase2 = self._erase(c, primed, hydro)
        bp_loss = bp_loss + self._ref_growth
        target2 = erase2 + bp_loss * hydro
        target1 = erase1 + bp_loss * (primed + hydro)
        substrate = self._writer_terms(reference_atp_mM, active, bp_total - primed - hydro, primed)
        target = np.array((target1, target2))
        self._writer_h = np.divide(target, substrate, out=np.full_like(target, 6.0), where=substrate > 0.0)
        self.reference_atp_to_adp_fmol_h = 2.0 * float((self._writer_h * substrate).sum()) * self.fmol_per_u
        self.reference_gtp_to_gdp_fmol_h = float(hydrolysis @ nucleotide) * self.fmol_per_u
        self.reference_mtorc1_active_u = float(active)

    @staticmethod
    def _bp(c):
        return np.array([c[gene] for gene in BP])

    def _totals(self, c):
        ragulator = min(c[f"LAMTOR{i}"] for i in range(1, 6))
        rag = min(c["RRAGA"] + c["RRAGB"], c["RRAGC"], ragulator)
        kinase = min(c["MTOR"], c["RPTOR"], c["MLST8"])
        return np.array((rag, rag, self.p.rheb_lysosomal_fraction * c["RHEB"], kinase))

    def _loss(self, c, intrinsic_loss_scale):
        values = self._intrinsic if intrinsic_loss_scale is None else self._intrinsic * intrinsic_loss_scale
        def parent(gene):
            return float(values[self._indices[gene]])

        ab = c["RRAGA"] + c["RRAGB"]
        ab_loss = (c["RRAGA"] * parent("RRAGA") + c["RRAGB"] * parent("RRAGB")) / ab if ab else 0.0
        rag_loss = max(ab_loss, parent("RRAGC"), *(parent(f"LAMTOR{i}") for i in range(1, 6)))
        kinase_loss = max(parent("MTOR"), parent("RPTOR"), parent("MLST8"))
        return np.array((rag_loss, rag_loss, parent("RHEB"), kinase_loss)), np.array([parent(gene) for gene in BP])

    def _switch(self, c, gtp, gdp, leucine, arginine, sam, lysosomal_arginine, pump_relative=1.):
        p = self.p
        # Human GATOR2 is a cage of 2 WDR24, 4 MIOS, 2 WDR59, 6 SEH1L
        # and 2 SEC13 (PMC9464592). Apo Sestrins partition this same
        # capacity. Apply the leucine effect once, to the GATOR1 GAP.
        gator2 = min(c["WDR24"] / 2.0, c["MIOS"] / 4.0, c["WDR59"] / 2.0,
                     p.gator2_seh1l_fraction * c["SEH1L"] / 6.0,
                     p.gator2_sec13_fraction * c["SEC13"] / 2.0)
        sestrin_apo = (c["SESN1"] + c["SESN2"]) * p.sestrin_leucine_half_mM / (p.sestrin_leucine_half_mM + leucine)
        bound_gator2 = _bound(gator2, sestrin_apo, p.sestrin_dock_kd_u)
        free_gator2 = gator2 - bound_gator2
        restricted = p.gator2_inhibition_half_u / (p.gator2_inhibition_half_u + free_gator2)
        # l10_kicstor and l05_samtor. KICSTOR bounds localized GATOR1;
        # apo-SAMTOR relieves its inhibition in the corresponding fraction.
        kicstor = min(c["SZT2"], c["KPTN"], c["ITFG2"], c["KICS2"])
        gap = min(c["DEPDC5"], c["NPRL2"], c["NPRL3"], kicstor)
        samtor = p.samtor_gap_fraction * p.samtor_half_mM / (p.samtor_half_mM + sam)
        inhibited_gap = gap * ((1.0 - samtor) * restricted + samtor)

        # SLC38A9 senses lysosomal arginine (PMID 30181260). In the
        # absence of resolved lumenal Arg, the live cytosolic concentration
        # provides a bounded proportional proxy. This reads Arg only.
        lys_arg = p.lysosomal_arg_fraction * arginine if lysosomal_arginine is None else lysosomal_arginine
        # l08b_vatpase_raga. The lysosomal nutrient increment requires
        # V-ATPase–Ragulator contact. Basal exchange remains available.
        slc = c["SLC38A9"] * _sat(lys_arg, p.lysosomal_arg_half_mM) * pump_relative
        gtp_load = _sat(gtp, p.gtp_half_mM * (1.0 + gdp / p.gdp_half_mM))
        on = gtp_load * np.array((p.reload_h + p.slc38a9_per_u_h * slc, p.reload_h, p.reload_h))
        folliculin = min(c["FLCN"], c["FNIP1"] + c["FNIP2"])
        # Dual TSC2 catalytic arms are counted from a 2:2:1 human TSC
        # complex (doi:10.1038/s41467-020-20522-4). A basal lysosomal access
        # fraction absorbs the unresolved insulin/AKT branch in l05_4ebp1.
        tsc = min(c["TSC1"] / 2.0, c["TSC2"] / 2.0, c["TBC1D7"])
        hydrolysis = np.array((p.rag_ab_basal_h + p.gator1_per_u_h * inhibited_gap,
                               p.folliculin_per_u_h * folliculin, p.rheb_basal_h + p.tsc_per_u_h * tsc))
        ragulator = min(c[f"LAMTOR{i}"] for i in range(1, 6))
        eject = p.ragulator_per_u_h * ragulator * _sat(gdp, p.gdp_half_mM)
        off = hydrolysis + np.array((0.0, eject, 0.0))
        return on, off, hydrolysis, (free_gator2, gap, inhibited_gap, samtor, lys_arg, eject)

    def _recruitment(self, nucleotide, rag_total):
        c_gdp_fraction = 1.0 - nucleotide[RAG_C_GTP] / rag_total if rag_total > 0 else 0.0
        return self.p.recruit_per_u_h * nucleotide[RAG_A_GTP] * c_gdp_fraction

    def _erase(self, active_u, primed, hydro):
        factor = self.p.ppm1g_turnover_h * active_u["PPM1G"] / (self.p.ppm1g_half_u + primed.sum() + hydro.sum())
        return factor * primed, factor * hydro

    def _writer_terms(self, atp, mtor, bare, primed):
        shared = mtor * _sat(atp, self.p.atp_half_mM) / (self.p.bp_site_half_u + bare.sum() + primed.sum())
        return shared * np.array((bare, primed))

    def initial(self):
        return self._initial.copy()

    def repressor_u(self, state, active_u):
        total = self._bp({gene: max(0.0, active_u.get(gene, 0.0)) for gene in BP})
        hyper = np.minimum(total, np.maximum(0.0, state[HYPER]))
        return float((total - hyper).sum())

    def flux(self, state, *, active_u, atp_mM, gtp_mM, gdp_mM, leucine_mM,
             arginine_mM, sam_mM, growth_h, intrinsic_loss_scale=None, lysosomal_arginine_mM=None,
             pump_relative=1.):
        p = self.p
        c = {gene: max(0.0, float(active_u.get(gene, 0.0))) for gene, _ in GENES}
        x = np.maximum(0.0, state)
        atp, gtp, gdp, leu, arg, sam = (max(0.0, value) for value in
                                        (atp_mM, gtp_mM, gdp_mM, leucine_mM, arginine_mM, sam_mM))
        lys_arg = None if lysosomal_arginine_mM is None else max(0.0, lysosomal_arginine_mM)
        totals = self._totals(c)
        complex_loss, bp_loss = self._loss(c, intrinsic_loss_scale)
        on, off, hydrolysis, diagnostics = self._switch(c, gtp, gdp, leu, arg, sam, lys_arg, pump_relative)
        nucleotide = np.minimum(totals[:3], x[:3])
        loaded = on * (totals[:3] - nucleotide)
        d_nucleotide = loaded - off * nucleotide - (complex_loss[:3] + growth_h) * x[:3]
        d_nucleotide -= p.p_repartition_h * (x[:3] - nucleotide)

        recruited = min(totals[MTOR_RECRUITED], x[MTOR_RECRUITED])
        recruitment = self._recruitment(nucleotide, totals[0])
        d_recruited = (recruitment * (totals[MTOR_RECRUITED] - recruited) - p.release_h * recruited
                       - (complex_loss[MTOR_RECRUITED] + growth_h) * x[MTOR_RECRUITED]
                       - p.p_repartition_h * (x[MTOR_RECRUITED] - recruited))
        active = recruited * _sat(nucleotide[RHEB_GTP], p.rheb_half_u)

        # l06_bp1_priming/l05_4ebp1 and l10_ppm1g. Pool Thr37/46 as one
        # two-phosphate step and Thr70/Ser65 as a second pair. The first
        # form retains its repressor competence. Newly delivered protein
        # joins bare and inherits the parent turnover hazard in each form.
        bp = self._bp(c)
        hyper = np.minimum(bp, x[HYPER])
        primed = np.minimum(bp - hyper, x[PRIMED])
        bare = bp - hyper - primed
        write1, write2 = self._writer_h * self._writer_terms(atp, active, bare, primed)
        erase1, erase2 = self._erase(c, primed, hyper)
        d_primed = (write1 - write2 + erase2 - erase1 - (bp_loss + growth_h) * x[PRIMED]
                    - p.p_repartition_h * (x[PRIMED] - primed))
        d_hyper = (write2 - erase2 - (bp_loss + growth_h) * x[HYPER]
                   - p.p_repartition_h * (x[HYPER] - hyper))

        # Fast nucleotide exchange is buffered relative to the much
        # larger free nucleotide pool. Charge one GTP -> GDP for each
        # completed hydrolysis. Ragulator's nonhydrolytic exchange has
        # zero net nucleotide cost at this bookkeeping scale.
        scale = self.fmol_per_u
        gtp_h = float(hydrolysis @ nucleotide) * scale
        atp_h = 2.0 * float(write1.sum() + write2.sum()) * scale
        # Phosphatase reactions and subsequent processing of retired
        # phosphopeptides return the corresponding inorganic phosphate.
        erase_pi = 2.0 * float(erase1.sum() + erase2.sum()) * scale
        turnover_pi = float(bp_loss @ (2.0 * primed + 4.0 * hyper)) * scale
        free_gator2, gator1, gap, samtor, lysosomal, eject = diagnostics
        repressor = float((bp - hyper).sum())
        return MTORFlux(
            np.r_[d_nucleotide, d_recruited, d_primed, d_hyper], repressor, active,
            atp_h, gtp_h, gtp_h + erase_pi + turnover_pi,
            {"mtor_rag_dimer_u": float(totals[0]),
             "mtor_rag_ab_gtp_u": float(nucleotide[RAG_A_GTP]),
             "mtor_rag_c_gdp_u": float(totals[0] - nucleotide[RAG_C_GTP]),
             "mtor_rheb_gtp_u": float(nucleotide[RHEB_GTP]),
             "mtorc1_recruited_u": recruited,
             "mtorc1_active_u": active,
             "mtor_gator2_free_u": free_gator2,
             "mtor_gator1_lysosomal_u": gator1,
             "mtor_gator1_effective_gap_u": gap,
             "mtor_samtor_gator1_fraction": samtor,
             "mtor_lysosomal_arginine_mM": lysosomal,
             "mtor_ragulator_ejected_gtp_fmol_h": eject * float(nucleotide[RAG_C_GTP]) * scale,
             "mtor_eif4ebp_repressor_u": repressor,
             "mtor_eif4ebp1_hyper_u": float(hyper[0]),
             "mtor_eif4ebp2_hyper_u": float(hyper[1]),
             "mtor_rag_rheb_gtp_to_gdp_fmol_h": gtp_h,
             "mtor_eif4ebp_atp_to_adp_fmol_h": atp_h})
