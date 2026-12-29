"""Resolve O60760 GO:0004667 (RHEA:10600) separately from GO:0004364.

UniProt O60760 function and human H-PGDS structural work PMID 12627223
distinguish prostaglandin isomerization from glutathione conjugation.
GSH occupies a catalytic site but is not converted to GSSG or incorporated
into PGD2. Only reversible loading changes free GSH. Assume permissive
magnesium and count active-site equivalents rather than dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProstaglandinIsomerase(Component):
    source = (
        "Assume 1 T capture and 2 T residence at unit GSH, with 1/T "
        "PGH2 turnover at unit loaded capacity. Synthetic low-load "
        "comparison excluding electrophile conjugation and product loss."
    )
    free: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=binding * free * cofactor,
                 per_cycle=[spend(1, free), spend(1, cofactor), form(1, active)])
    unload = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, free), form(1, cofactor)])
    convert = flow(source=substrate, target=product, rate=activity * active * substrate,
                   publish_total=True)


free, active, pgh2, pgd2 = (
    cell.stock(cytosol, name, U) for name in ("hpgds_empty", "hpgds_gsh", "pgh2", "pgd2")
)
route = ProstaglandinIsomerase(free=free, cofactor=gsh, active=active, substrate=pgh2, product=pgd2)
# Stable enzyme during this optional binding pulse, without replacement.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U, pgh2: 0 * U, pgd2: 0 * U}
