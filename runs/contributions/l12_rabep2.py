"""Q9H5N1. PMID 29425100 in human endothelial cells supports Rab4
association and VEGFR2 recycling, with increased PTP1B exposure on
prolonged early endosomal residence. Use Rab4A for the Rab4 cohort.
No scaling from whole hepatocyte abundance to endothelial endosomes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_cadm4 import marked, inside
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ptpn1 import active
from runs.contributions.l11_rab4a import rab
from runs.contributions.l12_gipc1 import arrived
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FastRecycling(Component):
    source = (
        "Assume one effector per GTP-Rab4A and one receptor equivalent "
        "per return. Lump sorting and surface fusion, retaining Tyr1175 "
        "and returning Rab4A still loaded as in l11_rab4a. Assume 1 T "
        "encounters at unit input, 1 T idle residence and fourfold slower "
        "PTP1B access here than in the peripheral GIPC1 cohort."
    )
    effector: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.25 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    rab_access = share(switch, capacity=ceiling * switch, grant=proportional)
    exits = share(ready, capacity=ceiling * ready, grant=proportional)
    fate = share(receptor, capacity=ceiling * receptor, grant=proportional)
    recruit = cycle(rate=binding * switch * effector,
                    per_cycle=[move(1, switch, ready), spend(1, effector)])
    unload = cycle(rate=release * ready,
                   per_cycle=[move(1, ready, switch), form(1, effector)])
    recycle = cycle(rate=transit * ready * receptor,
                    per_cycle=[move(1, ready, switch), form(1, effector), move(1, receptor, surface)],
                    publish_extent=True)
    erase = cycle(rate=removal * enzyme * receptor,
                  per_cycle=[move(1, receptor, plain), form(1, pi)])


free = cell.stock(cytosol, "endosomal_rabep2", U)
ready = cell.stock(cytosol, "rab4a_gtp_rabep2", U)
parts: tuple[Component, ...] = (
    FastRecycling(effector=free, switch=rab, ready=ready, receptor=arrived,
                  surface=marked, enzyme=active, plain=inside, pi=phosphate_c),
)
# At equal GIPC1 delivery compare CADM4 capture and Pi release across
# effector inputs. Include ready in both Rab4 and RABEP2 balances.
start: dict[Stock, Quantity] = {free: 0 * U, ready: 0 * U}
