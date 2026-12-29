"""V1a receptor entry and rapid return after an AVP pulse.

Compare GNA11 exchange, pit occupancy and surface recovery. Include
one AVP per bound through entered receptor, then count payload after
separation. Only coexpressed V2R scenarios compete for the same AVP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_avpr2_arrb as v2
from runs.contributions.l01_pax2 import avp
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rgs3 import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class V1Binding(SkaPairing):
    source = "P37288 PMID 9322919. Assume 1 T unit AVP capture and 2 T residence."


class V1Return(Component):
    source = (
        "PMC341772 HEK293T receptor trafficking. Model V1a homomers "
        "without heterodimerization. Use GNA11 for Gq-family exchange "
        "as for HCRTR2. Assume rapid GRK priming and phosphatase "
        "reset implicit, 1 T unit ARRB2 capture and 1 T recycling "
        "including arrestin release. Stop ligand at internal separation."
    )
    bound: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    entered: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    payload: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    recognition = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    signal = cycle(rate=exchange * bound * resting * gtp,
                   per_cycle=[move(1, resting, active), move(1, gtp, gdp)], publish_extent=True)
    recruit = cycle(rate=recognition * bound * adaptor,
                    per_cycle=[move(1, bound, selected), spend(1, adaptor)])
    recycle = cycle(rate=recycling * entered,
                    per_cycle=[move(1, entered, surface), form(1, adaptor), form(1, payload)],
                    publish_extent=True)


surface, bound, selected, captured, entered, payload = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_avpr1a", "avp_avpr1a", "avp_avpr1a_arrb2", "avp_avpr1a_arrb2_neck",
    "entered_avp_avpr1a_arrb2", "endosomal_avp_from_v1a"))
parts: tuple[Component, ...] = (
    Access(pool=avp).named("avp_receptor_choice"),
    Access(pool=bound).named("v1a_release_or_arrb2"),
    V1Binding(first=surface, second=avp, pair=bound),
    V1Return(bound=bound, adaptor=v2.arrestin, selected=selected, entered=entered, surface=surface,
             payload=payload, resting=resting, active=active, gtp=v2.gtp, gdp=v2.gdp),
    v2.ArrestinSelection(epsin1=v2.epn1, inhibited=v2.occupied, surface=selected, pit=v2.neck,
                         captured=captured, internal=entered, membrane=v2.bud, patch=v2.coated,
                         epsin=v2.membrane, coat=v2.lattice, adaptor=v2.amph, team=v2.dynamin,
                         donor=v2.gtp, released=v2.gdp, pi=v2.phosphate_c).named("avpr1a_entry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
