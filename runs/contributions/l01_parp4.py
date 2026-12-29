"""Compare free NAD and NNMT methylation at matched vault capacity.
Count one MVP site in free, occupied or modified states. Each modified
site retains one NAD-derived ADP-ribose and releases one nicotinamide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VaultTransfer(Component):
    source = (
        "Q9UKK3 RHEA:54424. PMID 10477748 vault assays identify MVP "
        "as substrate. Use mono transfer per PMID 25043379 and one "
        "PARP4 per accessible MVP subunit per human structure PMID "
        "40691181. Assume one eligible acidic site with release after "
        "transfer. Use 1 T encounter and transfer at unit inputs, 2 T "
        "residence before spontaneous exit. No inferred transport cargo."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    exits = share(occupied, capacity=limit * occupied, grant=proportional)
    bind = cycle(rate=capture * site * enzyme,
                 per_cycle=[move(1, site, occupied), spend(1, enzyme)])
    leave = cycle(rate=escape * occupied,
                  per_cycle=[move(1, occupied, site), form(1, enzyme)])
    mark = cycle(rate=activity * occupied * donor,
                 per_cycle=[move(1, occupied, modified), move(1, donor, released), form(1, enzyme)],
                 publish_extent=True)


active, sites, bound, marked = (
    cell.stock(cytosol, name, U) for name in (
        "active_parp4", "vault_mvp_sites", "vault_mvp_parp4", "vault_mvp_mar",
    )
)
parts: tuple[Component, ...] = (
    VaultTransfer(enzyme=active, site=sites, occupied=bound, modified=marked, donor=nad, released=nicotinamide),
    synthesis(active, 0 * U / T, source="Optional cytosolic PARP4 pulse."),
    degradation(active, 0.05 / T, source=(
        "Assume 20 T free lifetime. PMID 29449567 Data 2 row 3262 "
        "hepatocyte half-lives 19.155 and 19.684 h are total protein, "
        "with no mapping of hours to T. Exclude them from rate fitting."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, sites, bound, marked)}
