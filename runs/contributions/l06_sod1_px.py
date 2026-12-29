"""Human-GEM 2.2.0 MAR08415 (CC BY 4.0), P00441.
At fixed local radical pulse compare CCS availability, PEX5
remaining for ACOT4, and catalase input. One CCS per SOD1 site
carried through delivery. Each completed redox cycle converts
two local radicals to one peroxide and one oxygen. Buffer protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_sod1 as ref, l05_catalase as local, l08_pts1 as pts
from runs.contributions.l07_smarcd1_acox1 import OxidaseImport
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Shuttle(Component):
    source = (
        "PMID 19686298 mammalian CCS piggyback evidence. Optional "
        "human cohort. Lump maturation and oligomerization into site "
        "equivalents, treating resting SOD1 as exchangeable with "
        "CCS-competent sites. Assume 1/T unit association and "
        "intraperoxisomal dissociation. No CCS recycling assumed."
    )
    cyt: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * cyt * carrier,
                 per_cycle=[move(1, cyt, pair), spend(1, carrier)])
    separate = cycle(rate=release * imported,
                     per_cycle=[move(1, imported, free), form(1, internal)], publish_extent=True)


class PairImport(OxidaseImport):
    source = "PMID 19686298. Assume shared ACOT4 PTS1 unit capture, docking and transit."


ccs, pair, loaded, held = outer = tuple(cell.stock(cytosol, name, U) for name in (
    "pts1_ccs", "ccs_sod1", "pex5_ccs_sod1", "pex5_ccs_sod1_on_site",
))
imported, internal, rest, reduced, radical = inner = tuple(
    cell.stock(local.peroxisome, name, U) for name in (
        "imported_ccs_sod1", "released_ccs", "sod1_cu2_sites", "sod1_cu1_sites", "superoxide",
    )
)
parts: tuple[Component, ...] = (
    Shuttle(cyt=ref.rest, carrier=ccs, pair=pair, imported=imported, free=rest, internal=internal),
    PairImport(cargo=pair, carrier=pts.pex5, loaded=loaded, site=pts.available, held=held,
               retained=pts.retained, enzyme=imported),
    ref.CopperDismutation(oxidized_site=rest, reduced_site=reduced, radical=radical,
                          gas=local.oxygen, product=local.peroxide).named("px_sod1"),
    Access(pool=rest).named("px_sod1_rest_access"),
    Access(pool=radical).named("px_superoxide_access"),
    degradation(rest, ref.loss, source="Assume l03_sod1 hepatocyte proxy after import."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*outer, *inner)}
