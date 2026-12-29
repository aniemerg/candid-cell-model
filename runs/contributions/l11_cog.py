"""Retrograde intra-Golgi traffic, tracked on the cytosolic membrane face.

Use one synthetic pulse of vesicles and a smaller reusable set of fusion
sites. Each U of vesicle equivalents engages one U of COG sites until
fusion and one U of ready SNARE sets at fusion. Stoichiometric ratios
describe effective capacity, not molecule counts. All rates are estimates
on the shared T scale. At reference abundance each step acts within a few
T so serial delays and repeated use of the limited sites are observable.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CogCapture(Component):
    source = (
        "R03 CPX-6199 Description and assembly (heterooctamer, ECO:0005547). "
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC9969905/ reports vesicle "
        "accumulation after 30 min of COG4 depletion in human RPE1 cells. "
        "Use this direction to test prolonged retention of untethered "
        "vesicles, without converting minutes to T. Assume only COG capture "
        "for this cohort and no dissociation before fusion."
    )
    mobile: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    tether = cycle(
        rate=capture * mobile * sites,
        per_cycle=[spend(1, mobile), spend(1, sites), form(1, held)],
    )


class GolgiFusion(Component):
    source = (
        "PMC9969905, GS28 and GS15 on COG-dependent carriers. Pool the "
        "complementary SNAREs into a ready set that becomes a cis complex "
        "at fusion. Release the COG site and retain delivered membrane."
    )
    held: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    pairing = parameter(2 / (U * T), nonnegative=True)
    fuse = cycle(
        rate=pairing * held * ready,
        per_cycle=[spend(1, held), spend(1, ready), form(1, delivered),
                   form(1, sites), form(1, cis)],
    )


class SnareReuse(Component):
    source = (
        "https://pubmed.ncbi.nlm.nih.gov/25814585/ single-molecule SNARE "
        "disassembly in vitro by NSF with alpha-SNAP, one ATP turnover round. "
        "Borrow ATP dependence only. Assume one pooled ATP unit per reset, "
        "not one molecule per complex. Phosphate, water and alpha-SNAP are "
        "implicit. Hold active NSF hexamers fixed over this short pulse, "
        "assuming negligible protein turnover and rapid diffusional access."
    )
    nsf: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = cycle(
        rate=activity * nsf * cis * atp,
        per_cycle=[spend(1, cis), spend(1, atp), form(1, ready), form(1, adp)],
        publish_extent=True,
    )


mobile = cell.stock(cytosol, "golgi_retrograde_vesicles", U)
cog = cell.stock(cytosol, "free_cog_sites", U)
held = cell.stock(cytosol, "cog_tethered_vesicles", U)
delivered = cell.stock(cytosol, "retrograde_golgi_membrane", U)
ready = cell.stock(cytosol, "golgi_ready_snare_sets", U)
cis = cell.stock(cytosol, "golgi_cis_snare_sets", U)
nsf = cell.stock(cytosol, "active_nsf_hexamer", U)
capture = CogCapture(mobile=mobile, sites=cog, held=held)
fusion = GolgiFusion(held=held, sites=cog, delivered=delivered, ready=ready, cis=cis)
reuse = SnareReuse(nsf=nsf, cis=cis, ready=ready, atp=atp_c, adp=adp_c)
# Retrograde capture, golgin bridges and l11_copi_cis_tether all draw on free sites.
# Retrograde fusion, reservations and tethered anterograde carriers all draw on ready sets.
parts: tuple[Component, ...] = (capture, fusion, reuse, Access(pool=cog).named("free_cog_sites_access"),
                                Access(pool=ready).named("golgi_ready_snare_sets_access"))
start: dict[Stock, Quantity] = {
    mobile: 1 * U, cog: 0.5 * U, held: 0 * U, delivered: 0 * U,
    ready: 0.25 * U, cis: 0 * U, nsf: 1 * U,
}
