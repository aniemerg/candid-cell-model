"""Adipocyte-limited PPARgamma2 response and ER elongation demand.

Supply 0.001 U active ELOVL3 promoter equivalents with unmodified
PPARgamma2. At fixed input vary PIAS1 and follow ELOVL3 translation,
SCD5 desaturation and FASN use. The marked cohort retains a single tag.
Count two CoA groups across each condensation and one carbon lost as CO2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l06_scd5 import stearoyl
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias1 import ReceptorLicensing, pias1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PpargTransfer(ReceptorLicensing):
    source = (
        "Reactome R-HSA-4717461. Choose PIAS1 and borrow 1 U/T at "
        "unit inputs from l10_pias1. Product denotes SUMO1-modified "
        "PPARgamma2, assumed unable to support the inducible increment "
        "until editing outside this short response. Other partners buffered."
    )


class ElovlTemplate(MNTTemplate):
    source = (
        "PMC6275522 reports elevated Elovl3 expression in mouse adipocytes "
        "lacking PPARgamma Lys107 SUMOylation. Transfer direction only to "
        "a human reporter. Assume rapid processing and export, with basal "
        "expression outside this promoter cohort."
    )


class StearoylExtension(Component):
    source = (
        "PMC2973002 human ELOVL substrate comparisons in HEK293T membranes. "
        "Track C18:0 condensation alone before reduction. Treat translated "
        "enzyme as ER-ready and use the cytosolic face. Assume 1 U/T "
        "at unit stocks with competing malonyl access capped at 2/T."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    condense = cycle(rate=activity * enzyme * chain * extender,
                     per_cycle=[spend(1, chain), spend(1, extender), form(1, product),
                                form(1, cofactor), form(1, gas)], publish_extent=True)


# l04_pparg_rxra: each active or marked equivalent also holds one RXRalpha.
active = cell.stock(nucleus, "elovl3_pparg2", U)
marked = cell.stock(nucleus, "elovl3_sumo1_pparg2", U)
message = cell.stock(cytosol, "elovl3_mrna", U)
inactive = cell.stock(cytosol, "inactive_elovl3_mrna", U)
engaged = cell.stock(cytosol, "elovl3_ribosomes", U)
enzyme = cell.stock(cytosol, "er_active_elovl3", U)
product = cell.stock(cytosol, "three_oxoeicosanoyl_coa", U)
parts: tuple[Component, ...] = (
    PpargTransfer(ligase=pias1, precursor=active, productive=marked, loaded=charged, spent=free),
    ElovlTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("elovl3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=enzyme).named("elovl3_translation"),
    degradation(enzyme, 0.1 / T, source="Assume 10 T mean lifetime of active elongase."),
    Access(pool=malonyl).named("malonyl_coa_access"),
    # The occupied promoter is drawn by pair escape in l04_pparg_rxra, by
    # the PIAS1 transfer above and by both coactivator recruitments in
    # l07_pparg_coactivator, so its one sharing policy sits here.
    Access(pool=active).named("elovl3_pparg2_access"),
    StearoylExtension(enzyme=enzyme, chain=stearoyl, extender=malonyl, product=product, cofactor=coa, gas=gas),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, marked, message, inactive, engaged, enzyme, product)}
