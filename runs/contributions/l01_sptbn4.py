"""Optional cardiac disc pulse with l02_scn5a activation enabled.
Compare late sodium entry and Na/K pump demand at equal peak drive
across spectrin site inputs. Count marked channels with inactive pores
and each tethered kinase with free CaMKII. One phosphate per late pore.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_scn5a import inactive, pulse
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import sodium_in, sodium_out, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DiscKinase(Component):
    source = (
        "PMID 20877009 and doi:10.1161/CIRCULATIONAHA.114.015218, "
        "mouse cardiac beta-IV spectrin targeting and Ser571-dependent "
        "late current. Assume one active CaMKII equivalent per site, "
        "1 T binding at unit input and 2 T residence. Resolve only "
        "post-peak pores as targets, an accounting choice without "
        "state-specific kinase preference. Assume 1 T transfer at unit "
        "inputs, 2 T buffered reset and 1% residual open duty. Retain "
        "the original permeability and inward-drive convention."
    )
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    duty = parameter(0.01, within=(0, 1))
    bind = cycle(rate=binding * site * free, per_cycle=[move(1, free, bound), spend(1, site)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, free), form(1, site)])
    mark = cycle(rate=transfer * bound * spent * atp,
                 per_cycle=[move(1, spent, late), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * late, per_cycle=[move(1, late, spent), form(1, pi)])
    entry = flow(source=external, target=internal,
                 rate=duty * pulse.permeability * late * external, publish_total=True)


site, free, bound, late = (
    cell.stock(cytosol, name, U) for name in (
        "disc_sptbn4_sites", "cardiac_active_camk2d", "disc_sptbn4_camk2d", "nav15_late_ps571",
    )
)
parts: tuple[Component, ...] = (
    DiscKinase(site=site, free=free, bound=bound, spent=inactive, late=late, external=sodium_out,
               internal=sodium_in, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Optional preactivated cardiac delta isoform cohort."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime, protected when bound."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, free, bound, late)}
