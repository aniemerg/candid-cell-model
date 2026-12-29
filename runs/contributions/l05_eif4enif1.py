"""Q9NRA8 PMID 10856257. Human cell and importin binding studies
support 4E-T-mediated eIF4E import. Resolve one closed transporter
pulse. Borrow H1.0 NUP98 availability as a passage proxy, 1/T
at unit sites with importin cycling implicit. Use MAP1B cap partner
kinetics for eIF4E capture. Model nuclear release then XPO1-dependent
4E-T return with l08_cby1 stripping and Ran turnover. Count eIF4E
across both compartments including cargo complexes. Assume a 1 T
effective independent return of eIF4E, pooling export carriers.
No nuclear eIF4E-dependent transcript assigned."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import l04_h10_export as h, l08_cby1 as p


class CapFactorTransport(Component):
    source = __doc__
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    xpo1: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    binding = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    return_rate = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * factor * carrier,
                    per_cycle=[spend(1, factor), spend(1, carrier), form(1, bound)])
    release = cycle(rate=escape * bound,
                    per_cycle=[spend(1, bound), form(1, factor), form(1, carrier)])
    enter = cycle(rate=transit * bound * (resident + primed),
                  per_cycle=[spend(1, bound), form(1, imported), form(1, nuclear)],
                  publish_extent=True)
    recover = flow(source=imported, target=factor, rate=return_rate * imported)
    exit_carrier = cycle(rate=p.route.transit * nuclear * xpo1 * ran,
                         per_cycle=[spend(1, nuclear), spend(1, xpo1), spend(1, ran), form(1, arrived)])
    strip = cycle(rate=p.route.stripping * ranbp2 * arrived,
                  per_cycle=[spend(1, arrived), form(1, stripped), form(1, carrier)])


carrier = cell.stock(cytosol, "free_eif4enif1", U)
bound = cell.stock(cytosol, "eif4enif1_eif4e", U)
imported = cell.stock(nucleus, "available_eif4e", U)
nuclear = cell.stock(nucleus, "free_eif4enif1", U)
arrived = cell.stock(cytosol, "xpo1_ran_eif4enif1", U)
reaction = CapFactorTransport(
    carrier=carrier,
    bound=bound,
    imported=imported,
    nuclear=nuclear,
    arrived=arrived,
    factor=h.factor,
    resident=h.npc.resident,
    primed=h.npc.primed,
    xpo1=p.xpo1,
    ran=p.ran_gtp,
    ranbp2=p.ranbp2,
    stripped=p.stripped,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    carrier: 0 * U,
    bound: 0 * U,
    imported: 0 * U,
    nuclear: 0 * U,
    arrived: 0 * U,
}
