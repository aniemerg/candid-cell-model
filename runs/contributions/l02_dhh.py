"""Partition an optional DHH precursor between cleavage and intact export.

R03 O43323 rows 42822–23 and 42830 (ISS). Human DHH expression in
J Med Genet 56:434 (https://jmg.bmj.com/content/56/7/434) suggests a
substantial uncleaved fraction. PMID 19920144 supports surface traffic
of full-length Hedgehog proteins. Test COPII access for intact DHH as
a hypothesis. Stop at surface arrival or formation of paired fragments,
without assigning signaling activity or onward transport to either.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l11_copii as coat
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SterolTransfer(Component):
    source = (
        "O43323 GO:0140853. The precursor supplies its own catalytic "
        "domain and can react only once. Consume one shared ER cholesterol "
        "to esterify the C terminus of the N fragment. Assume 0.2/T at "
        "unit cholesterol, slower than unit-coat export at 0.9/T. "
        "No inference about precursor synthesis or membrane leaflet access."
    )
    precursor: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    processing = parameter(0.2 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    cleave = cycle(
        rate=processing * precursor * sterol,
        per_cycle=[spend(1, precursor), spend(1, sterol), form(1, modified), form(1, detached)],
        publish_extent=True,
    )


precursor, modified, detached, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, "dhh_" + label, U)
    for label in ("er_intact", "cholesteryl_n", "cleaved_c", "copii", "outbound", "golgi", "surface")
)
transfer = SterolTransfer(precursor=precursor, sterol=cholesterol, modified=modified, detached=detached)
export = coat.Budding(cargo=precursor, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("dhh_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("dhh_surface")
parts: tuple[Component, ...] = (
    transfer, export, delivery,
    # Both lectins in l11_hh_cterm_erad capture the released C fragment.
    # One policy for them, owned here with the stock.
    Access(pool=detached).named("dhh_cleaved_c_access"),
)
# Pulse precursor at varied cholesterol input. Each modified fragment accounts
# for one cholesterol debit and one precursor, with a matching C fragment.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (precursor, modified, detached, loaded, outbound, golgi, surface)
}
