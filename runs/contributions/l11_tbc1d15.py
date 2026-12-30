"""Mitochondrial FIS1 recruits TBC1D15 to reset the accessible RAB7A pool.

In a late endolysosomal contact context, vary FIS1 sites at the same
GAP supply. Accelerated return to GDP limits PDZD8-mediated lipid exchange
and RILP-dependent inward traffic. Neither contact partner consumes Rab.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l08_mcc import gdp, gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ContactReset(Component):
    source = (
        "R-HSA-8854329, PMID 29364868 mammalian mitochondria-lysosome "
        "untethering. Assume rapid mixing of late endosomal and lysosomal "
        "Rab7 and one GAP per FIS1 site. Pool contact probability into "
        "activity. Set 1 T encounter at unit partners, 2 T residence, "
        "0.5 U docked GAP matching the MCC background reset. Water buffered. "
        "Allocate at combined demand with one U docked GAP."
    )
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(0.75 / T, nonnegative=True)
    access = share(loaded, capacity=limit * loaded, grant=proportional)
    dock = cycle(rate=binding * site * free, per_cycle=[move(1, free, local), spend(1, site)])
    detach = cycle(rate=release * local, per_cycle=[move(1, local, free), form(1, site)])
    reset = cycle(rate=activity * local * loaded,
                  per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


site = cell.stock(cytosol, "outer_mitochondrial_fis1_sites", U)
free = cell.stock(cytosol, "free_tbc1d15", U)
local = cell.stock(cytosol, "mitochondrial_fis1_tbc1d15", U)
route = ContactReset(site=site, free=free, local=local, loaded=gtp, spent=gdp, pi=phosphate_c)
supply = synthesis(free, 0.05 * U / T, source="Assume 0.5 U free reference matching MCC abundance.")
loss = degradation(free, 0.1 / T, source="Borrow MCC lifetime of 10 T for free GAP only.")
# Owner policy: detachment here and the LC3 bridge (l06_tbc1d15_lc3) both take docked GAP.
parts: tuple[Component, ...] = (route, supply, loss, Access(pool=local).named("mitochondrial_fis1_tbc1d15_access"))
start: dict[Stock, Quantity] = {site: 0 * U, free: 0.5 * U, local: 0 * U}


# TBC1D15 (UniProt Q8TC07, GO:0005096) supplies the cytosol pool read by ContactReset.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TBC1D15", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
