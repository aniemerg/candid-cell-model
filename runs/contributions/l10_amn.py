"""Q9BXJ7. At fixed IF-B12 and surface Cubam, compare cargo reaching
the ABCD4 pathway and DAB2 pit availability with optional apical ARH.
Include the ARH-loaded state in receptor, cargo and adaptor totals.
Each such state holds one AMN, three CUBN and one effective IF-B12.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions.l06_cubam import docked, internal, delivered, uptake
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativeSorting(Component):
    source = (
        "PMID 20088845 mammalian expression and interaction studies "
        "support alternative ARH or DAB2 engagement by AMN. Use one "
        "effective pit-associated LDLRAP1 per cargo-loaded receptor "
        "during an ileal pulse. Assume mutually exclusive capture, "
        "DAB2-like 2/(U T) recruitment and 1/T entry with complete "
        "uncoating. Reuse existing receptor recycling and cargo release "
        "destinations. No separate hepatocyte abundance inference."
    )
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    recruit = cycle(rate=uptake.recruitment * occupied * adaptor,
                    per_cycle=[move(1, occupied, pit), spend(1, adaptor)])
    enter = cycle(rate=uptake.entry * pit,
                  per_cycle=[move(1, pit, receptor), form(1, adaptor), form(1, cargo)],
                  publish_extent=True)


arh = cell.stock(cytosol, "apical_pit_ldlrap1", U)
loaded = cell.stock(cytosol, "arh_cubam_if_b12", U)
parts: tuple[Component, ...] = (
    Access(pool=docked).named("cubam_if_b12_adaptor_access"),
    AlternativeSorting(occupied=docked, adaptor=arh, pit=loaded, receptor=internal, cargo=delivered),
)
start: dict[Stock, Quantity] = {arh: 0 * U, loaded: 0 * U}
