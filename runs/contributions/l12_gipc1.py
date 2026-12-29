"""Dev Cell PII S1534580710001607. In endothelial cells synectin
and MYO6 move internalized VEGFR2 away from PTP1B exposure. In this
conditional cohort interpret the single l05_cadm4 mark as Tyr1175.
Count MYO6-bearing internal vesicles as available transport capacity,
not as free myosin. Assume permissive membrane adapters.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l05_cadm4 import inside_marked, inside
from runs.contributions.l11_myosin import internal
from runs.contributions.l11_ptpn1 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeTransit(Component):
    source = (
        "Assume one GIPC1 and one MYO6 carrier per accessible receptor "
        "unit. Use 1 T capture and travel at unit inputs, one ATP budget "
        "per trip. Retain PTP1B access during transit until arrival. "
        "Borrow l11_ptpn1 dilute rate. Return scaffold and carrier on "
        "arrival or loss of the signaling mark. Stop at the early endosome."
    )
    adaptor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    carriers = share(carrier, capacity=limit * carrier, grant=proportional)
    access = share(receptor, capacity=limit * receptor, grant=proportional)
    transit = share(loaded, capacity=limit * loaded, grant=proportional)
    association = parameter(1 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * adaptor * carrier * receptor,
                    per_cycle=[move(1, receptor, loaded), spend(1, adaptor), spend(1, carrier)])
    deliver = cycle(rate=travel * track * loaded * atp,
                    per_cycle=[move(1, loaded, arrived), form(1, adaptor), form(1, carrier),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)
    reset = cycle(rate=hydrolysis * enzyme * receptor,
                  per_cycle=[move(1, receptor, plain), form(1, pi)])
    abort = cycle(rate=hydrolysis * enzyme * loaded,
                  per_cycle=[move(1, loaded, plain), form(1, pi), form(1, adaptor), form(1, carrier)])


free = cell.stock(cytosol, "available_gipc1", U)
loaded = cell.stock(cytosol, "gipc1_myo6_phospho_vegfr2", U)
arrived = cell.stock(cytosol, "early_endosome_vegfr2_py1175", U)
parts: tuple[Component, ...] = (
    EndosomeTransit(adaptor=free, carrier=internal, receptor=inside_marked, loaded=loaded,
                    arrived=arrived, plain=inside, enzyme=active, track=filament,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Vary GIPC1 at matched receptor and PTP1B. Count loaded among GIPC1
# and MYO6 carriers, both loaded and arrived among marked receptors.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, loaded, arrived)}
