"""Two optional peptide cohorts compete for one surface CCKBR pool.

Compare gastrin alone and with CCK. Follow each peptide across free,
surface and internal states and count all complexes toward receptor
balance. Only surface complexes feed existing GNAQ exchange and PLC.
Include G protein bound nucleotide in the guanine balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_mrgprx4 import resting, active, signal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeptideBinding(Component):
    source = (
        "P32239 row 239872 and GO:0015054. PMID 21156802 reports both "
        "CCK and gastrin as full agonists with internalization. Borrow "
        "MCHR2 association and release for both, assume uptake matches "
        "release and retain internal complexes without recycling over "
        "this pulse. Bath and endosome indexed at cytosolic interface."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=ceiling * occupied, grant=proportional)
    bind = cycle(rate=on_rate * receptor * ligand,
                 per_cycle=[spend(1, receptor), spend(1, ligand), form(1, occupied)])
    release = cycle(rate=off_rate * occupied,
                    per_cycle=[spend(1, occupied), form(1, receptor), form(1, ligand)])
    enter = flow(source=occupied, target=internal, rate=uptake * occupied, publish_total=True)


class PeptideExchange(Component):
    source = (
        "Assume equal Gq efficacy as MRGPRX4. Share receptor sites "
        "at twice nominal turnover. Retain existing GTP hydrolysis and PLC."
    )
    receptor: Stock = reads_amount(U)
    gastrin: Stock = reads_amount(U)
    cck: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sites = share(receptor, capacity=ceiling * receptor, grant=proportional)
    exchange = cycle(
        rate=signal.activation * (gastrin + cck) * inactive * donor,
        per_cycle=[move(1, inactive, engaged), move(1, donor, displaced)], publish_extent=True,
    )


free = cell.stock(cytosol, "surface_cckbr", U)
gastrin, cck, g, c, gi, ci = (
    cell.stock(cytosol, name, U) for name in (
        "outside_gastrin", "outside_cck", "gastrin_cckbr", "cck_cckbr",
        "internal_gastrin_cckbr", "internal_cck_cckbr",
    )
)
parts: tuple[Component, ...] = (
    PeptideBinding(receptor=free, ligand=gastrin, occupied=g, internal=gi).named("gastrin_binding"),
    PeptideBinding(receptor=free, ligand=cck, occupied=c, internal=ci).named("cck_binding"),
    PeptideExchange(receptor=free, gastrin=g, cck=c, inactive=resting, engaged=active, donor=gtp, displaced=gdp).named("cckbr_peptideexchange"),
    # Outside CCK is also taken by the CCK1 receptor in l05_cck. One policy, owned here.
    Access(pool=cck).named("l01_outside_cck_access"),
)
start: dict[Stock, Quantity] = {free: 1 * U, gastrin: 0 * U, cck: 0 * U, g: 0 * U, c: 0 * U, gi: 0 * U, ci: 0 * U}
