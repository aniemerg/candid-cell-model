"""Compare DAB1 access to CRK and KRIT1 mobilization at fixed
GDP-Rap1A with varying C3G. Count recruited and empty in both
CRK and C3G totals. Empty retains one Rap1A after GDP release.
GTP binding returns the adaptor pair. The basal l05_rap1a route
remains available as other exchange activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cas import crk
from runs.contributions.l05_rap1a import idle, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalC3G(Component):
    source = (
        "Q13905 PMID 9268367 Crk enhancement of C3G-mediated Rap1 "
        "activation. PMID 11466412 PC12 endosomal Rap1 signaling "
        "with CrkL. Assume one CRK set can substitute in a shared "
        "membrane-accessible Rap1A cohort and permissive recruitment "
        "signals. Assume stable GEF during binding, 1 T unit "
        "encounters as in RAP1A, 2 T adaptor residence and no "
        "GDP rebinding during the short pulse."
    )
    adaptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * adaptor * enzyme,
                 per_cycle=[move(1, enzyme, recruited), spend(1, adaptor)])
    leave = cycle(rate=escape * recruited, per_cycle=[move(1, recruited, enzyme), form(1, adaptor)])
    unload = cycle(rate=exchange * recruited * resting,
                   per_cycle=[move(1, resting, empty), spend(1, recruited), form(1, gdp)])
    reload = cycle(rate=exchange * empty * gtp,
                   per_cycle=[move(1, empty, loaded), spend(1, gtp), form(1, recruited)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "mobile_rapgef1", U)
recruited = cell.stock(cytosol, "endosomal_crk_rapgef1", U)
empty = cell.stock(cytosol, "crk_rapgef1_nucleotide_free_rap1a", U)
parts: tuple[Component, ...] = (
    EndosomalC3G(adaptor=crk, enzyme=enzyme, recruited=recruited, resting=idle,
                 empty=empty, loaded=active, gdp=gdp, gtp=gtp),
    Access(pool=enzyme).named("rapgef1_access"),
    Access(pool=recruited).named("crk_c3g_access"),
    Access(pool=idle).named("rap1a_gdp_access"),
    synthesis(enzyme, 0 * U / T, source="Optional C3G pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow exposed RAP1A 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, recruited, empty)}
