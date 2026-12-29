"""Replace the intact-site pulse with free ER subunits. Vary SEC61A1
at fixed partner supply and compare soluble cargo delivery with membrane
insertion. Count alpha in channels, free sites and all translocating
states until the site's existing retirement step removes the allotment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_srpsec61 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelAssembly(Component):
    source = (
        "P61619 PMID 31831667 and PMID 32820719 support SEC61A1 in "
        "ribosome-associated SEC61. DOI 10.1016/j.str.2008.05.003 "
        "motivates one heterotrimer and one TRAP unit per active site. "
        "Count matched SEC61B and SEC61G as inventory, not a required "
        "assembly intermediate. Assume 1 T per stage at unit partners, "
        "2/T free alpha access and no turnover of partial sites during "
        "this pulse. Use cytosol-indexed ER surface as in l06_srpsec61. "
        "Hepatocyte hours in PMID 29449567 do not calibrate T."
    )
    alpha: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    trap: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(alpha, capacity=ceiling * alpha, grant=proportional)
    assembly = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * alpha * partners,
                     per_cycle=[move(1, alpha, channel), spend(1, partners)])
    recruit = cycle(rate=docking * channel * trap,
                    per_cycle=[move(1, channel, available), spend(1, trap)], publish_extent=True)


alpha = cell.stock(cytosol, "er_free_sec61a1", U)
partners = cell.stock(cytosol, "er_sec61b_sec61g_sets", U)
channel = cell.stock(cytosol, "er_sec61a1_channel", U)
trap = cell.stock(cytosol, "er_available_trap_units", U)
route = ChannelAssembly(alpha=alpha, partners=partners, channel=channel, trap=trap, available=site)
supply = synthesis(alpha, 0 * U / T, source="Optional ER alpha subunit input.")
loss = degradation(alpha, 0.05 / T, source="Borrow free site lifetime 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, partners, channel, trap)}
