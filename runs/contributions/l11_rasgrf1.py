"""Compare RASA1 recruitment after equal calcium pulses with and
without ER RASGRF1. Count four calcium and one CaM per active site.
Each exchange releases one GDP and places one GTP on membrane HRAS.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hras import off, on, gtp, gdp
from runs.contributions.l08_pde1b import calcium, repaired
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReticularExchange(Component):
    source = (
        "Q13972 PMID 27856453 endothelial ER stress calcium response, "
        "PMID 14749369 reticular HRAS activation. Begin at calcium "
        "mobilization. Assume bulk calcium reports local signal and "
        "the shared membrane HRAS pulse is ER accessible. Borrow ADCY1 "
        "CaM loading 1/(U² T), four ions per activation, 0.5/T escape. "
        "Use SOS1 unit exchange 1/(U² T) in a GTP-rich interval. "
        "Retain activated GEF and leave hydrolysis to existing HRAS routes."
    )
    free: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=binding * free * ca * cam,
                     per_cycle=[move(1, free, active), spend(4, ca), spend(1, cam)])
    release = cycle(rate=escape * active,
                    per_cycle=[move(1, active, free), form(4, ca), form(1, cam)])
    load = cycle(rate=exchange * active * inactive * donor,
                 per_cycle=[move(1, inactive, product), move(1, donor, displaced)],
                 publish_extent=True)


free = cell.stock(cytosol, "er_rasgrf1", U)
active = cell.stock(cytosol, "er_rasgrf1_cam_ca4", U)
parts: tuple[Component, ...] = (
    ReticularExchange(free=free, active=active, cam=repaired, ca=calcium, inactive=off,
                      product=on, donor=gtp, displaced=gdp),
    Access(pool=off).named("hras_gdp_access"),
    Access(pool=free).named("er_rasgrf1_access"),
    synthesis(free, 0 * U / T, source="Optional ER-associated RASGRF1 pulse."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime versus 2 T active residence."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
