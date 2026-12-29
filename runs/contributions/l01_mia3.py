"""Optional additional ER exit sites at fixed basal coat organization.
At matched COL7A1 and type III supply vary TANGO1 capacity. Compare
COPII allocation and extracellular dimer arrival. Count one trimer,
one HSP47 and one effective exit site while held. Release both proteins
at loading, with existing COPII budding and BMP1 processing downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col7_export import held, loaded
from runs.contributions.l02_hsp47 import active
from runs.contributions.l11_copii import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TangoLoading(Component):
    source = (
        "PMID 19269366, collagen VII export and TANGO1 retention at ER "
        "exit sites. PMC5068301 supports HSP47 as a bridge. Model one "
        "functional long-form site per bound trimer. Assume loading at "
        "twice l02_hsp47 basal coat capture after site recruitment, "
        "1 T recruitment at unit inputs and 2 T abort time. Existing "
        "effective export remains available only to unsequestered cargo."
    )
    site: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    allocation = share(occupied, capacity=limit * occupied, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1.8 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * site * cargo, per_cycle=[move(1, cargo, occupied), spend(1, site)])
    abort = cycle(rate=release * occupied, per_cycle=[move(1, occupied, cargo), form(1, site)])
    handoff = cycle(rate=capture * occupied * coat,
                    per_cycle=[move(1, occupied, loaded), spend(1, coat), form(1, site), form(1, chaperone)],
                    publish_extent=True)


site = cell.stock(cytosol, "er_tango1_long_sites", U)
occupied = cell.stock(cytosol, "er_tango1_hsp47_col7", U)
parts: tuple[Component, ...] = (
    TangoLoading(site=site, cargo=held, occupied=occupied, coat=free, chaperone=active, loaded=loaded),
)
start: dict[Stock, Quantity] = {site: 0 * U, occupied: 0 * U}
