"""At equal PHYH pulse vary AGPS precursor to compare shared PTS2
entry, processing and matrix oxygen demand. Count one chain through
all import and cleavage states. Keep hydroxylated thioester distinct
from pristanoyl-CoA until carbon removal and reactivation are resolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, spend, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome, oxygen
from runs.contributions.l06_tysnd1 import MatrixProcessing, active
from runs.contributions.l08_acot4 import succinate
from runs.contributions.l08_pts2 import ThiolaseImport, pex7, pex5l, available, occupied
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PhyhProcessing(MatrixProcessing):
    source = (
        "R-HSA-9033490 PMID 23459139 murine TYSND1-dependent PHYH "
        "localization. Transfer ACAA1 PTS2 import and 1 T unit capture "
        "and cleavage scales. Select processed iron-loaded enzyme only "
        "for activity. Buffer water, iron loading and maintenance."
    )


class PhytanoylHydroxylation(Component):
    source = (
        "UniProt PAHX_HUMAN PMID 10744784 branched substrate assays. "
        "Represent coupled turnovers only. Assume independent 1 U "
        "midpoints and 1/T saturated activity as in peroxisomal "
        "oxidation comparisons. CO2 originates from 2-oxoglutarate."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    react = cycle(rate=turnover * enzyme * ester / (1 * U + ester)
                  * keto / (1 * U + keto) * gas / (1 * U + gas),
                  per_cycle=[move(1, ester, product), move(1, keto, acid), spend(1, gas), form(1, carbon)],
                  publish_extent=True)


precursor, loaded, competent, docked = outside = tuple(cell.stock(cytosol, name, U) for name in (
    "phyh_precursor", "pex7_phyh", "pex5l_pex7_phyh", "phyh_pex5l_pex7_on_site",
))
imported, held, peptide, enzyme, ester, keto, product, carbon = inside = tuple(
    cell.stock(peroxisome, name, U) for name in (
        "imported_pro_phyh", "tysnd1_pro_phyh", "released_phyh_pts2", "active_phyh",
        "phytanoyl_coa", "2_oxoglutarate", "2_hydroxyphytanoyl_coa", "co2",
    )
)
parts: tuple[Component, ...] = (
    synthesis(precursor, 0 * U/T, source="Optional cytosolic PHYH precursor arrival."),
    degradation(enzyme, 0.05/T, source="Borrow ACAA1 20 T lifetime."),
    ThiolaseImport(precursor=precursor, receptor=pex7, loaded=loaded, long=pex5l,
                   competent=competent, docked=docked, vacant=available, occupied=occupied,
                   mature=imported).named("phyh_import"),
    PhyhProcessing(enzyme=active, precursor=imported, held=held, mature=enzyme, peptide=peptide),
    PhytanoylHydroxylation(enzyme=enzyme, ester=ester, keto=keto, gas=oxygen,
                           product=product, acid=succinate, carbon=carbon),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in outside + inside}
