"""EPS15 and HGS sort CBL-tagged MET to the lysosome and come back.

Reactome R-HSA-8875490 (release 99): the EPS15:HGS:STAM complex binds
HGF-bound, phosphorylated MET that CBL has monoubiquitinated, and
drives its endocytosis and lysosomal loss. PMID 12551915 (cultured
cells) shows Hrs and STAM as one ubiquitin-binding complex on early
endosomes with Eps15. PMID 19109251 (cultured epithelial cells) shows
Eps15 recruitment is needed for efficient MET downregulation.
PMID 15828871 reports HGF-induced Hrs-STAM phosphorylation of
unknown function, left out. The LRIG1 route of PMID 24828152 and
CIN85 with endophilin (R-HSA-8875482) are not built. No rates given.

The cell lacked the tagged receptor this step needs. Add it first:
the c-Cbl of l12_spry2 captures the phospho-MET of l10_srpx2 and
passes one ubiquitin package, as it does for EGFR. Then one EPS15
of l09_spopl and one HGS of l09_cdh1_lysosome, STAM implicit in the
HGS unit, hold one tagged MET. The held unit either falls apart,
which is the reuse route, or is delivered to the lysosome. Both
return EPS15 and HGS. So a scarce EPS15 or HGS, spent on FCHO1 pits,
SPOPL tagging, CDH1 or EGFR, leaves tagged MET at the membrane.

Tagged MET is counted outside free phospho-MET, so it leaves the
GRB2:SOS1, MUC20 and paxillin steps, an accounting limit and not a
reported effect. GAB1 marking is kept on every pre-lysosomal form
with the l06_met_gab1 law, so that route ends only at delivery.
Silent without HGF, MET and a c-Cbl pulse.

Compare GAB1 marks, lysosomal MET and CDH1 or EGFR sorting at equal
HGF and MET as EPS15 or HGS varies. Count MET and its HGF in the
CBL-held, tagged, sorting, luminal and residual stocks beside the
l10_srpx2 states. One tracer leucine per receptor as in l09_ppt1.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_pik3r1 as gab
from runs.contributions.l06_met_gab1 import MetGabSignal
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_cdh1_lysosome import hrs, lumen, protease
from runs.contributions.l09_spopl import client as eps15
from runs.contributions.l10_srpx2 import marked
from runs.contributions.l12_spry2 import CblRecognition, active as cbl, donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MetCblTagging(CblRecognition):
    source = (
        "Reactome input form of R-HSA-8875490, MET monoubiquitinated "
        "by CBL after HGF. Assumed. Borrow the EGFR values of "
        "l12_spry2: unit encounter and transfer 1/(U T), escape "
        "0.5/T, one charged package per receptor. CBL returns at "
        "tagging, where Reactome keeps it bound."
    )


class TaggedMetSorting(Component):
    source = (
        "R-HSA-8875490, PMID 12551915, PMID 19109251. Assumed "
        "coefficients. Capture 1/(U U T) at unit EPS15 and HGS and "
        "1/T delivery, the split of the 2 T Hrs sorting used for "
        "EGFR in l12_trak1. Escape 0.5/T, the usual 2 T residence. "
        "Delivery lumps pit entry, inward budding and fusion. "
        "Borrow 1/(U T) low-load lysosomal digestion, water buffered."
    )
    tagged: Stock = reads_amount(U)
    eps15: Stock = reads_amount(U)
    hgs: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    remnants: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    sort = cycle(rate=capture * tagged * eps15 * hgs,
                 per_cycle=[move(1, tagged, held), spend(1, eps15), spend(1, hgs)])
    release = cycle(rate=escape * held,
                    per_cycle=[move(1, held, tagged), form(1, eps15), form(1, hgs)])
    deliver = cycle(rate=transit * held, publish_extent=True,
                    per_cycle=[move(1, held, late), form(1, eps15), form(1, hgs)])
    digest = cycle(rate=cleavage * late * enzyme,
                   per_cycle=[move(1, late, remnants), form(1, leucine)], publish_extent=True)


class TaggedMetGabSignal(MetGabSignal):
    source = (
        "Assumed. CBL binds outside the docking site, so keep the "
        "l06_met_gab1 unit-input 1/T GAB1 mark on CBL-held, tagged "
        "and sorting MET. One ATP per mark."
    )


engaged, tagged, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "c_cbl_phospho_met_hgf", "ub_phospho_met_hgf", "eps15_hgs_ub_phospho_met_hgf",
))
late = cell.stock(lysosome, "luminal_ub_met_hgf", U)
remnants = cell.stock(lysosome, "ub_met_hgf_residual_equivalents", U)
parts: tuple[Component, ...] = (
    # The CIN85 route of l09_cin85_met takes tagged MET beside the EPS15:HGS
    # sorting below, so the pool needs one shared policy, declared here.
    Access(pool=tagged).named("ub_phospho_met_hgf_access"),
    MetCblTagging(free=cbl, client=marked, complexed=engaged, donor=donor,
                  tagged=tagged).named("l09_cbl_met_tagging"),
    TaggedMetSorting(tagged=tagged, eps15=eps15, hgs=hrs, held=held, late=late,
                     enzyme=protease, remnants=remnants,
                     leucine=lumen).named("l09_eps15_hgs_met_sorting"),
    *(TaggedMetGabSignal(receptor=state, adaptor=gab.adaptor, site=gab.site, atp=gab.atp_c,
                         adp=gab.adp_c).named("l09_met_gab1_" + label)
      for state, label in ((engaged, "cbl_held"), (tagged, "tagged"), (held, "sorting"))),
)
# The ubiquitin package and the phosphates stay with the receptor into
# the residual ledger, without assuming free ubiquitin is returned.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, late, remnants)}
