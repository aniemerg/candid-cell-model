"""Supply a surface GPR55 cohort and GDP-bound G alpha13 with shared beta-gamma.

Vary external lysophosphatidylinositol to follow retention of beta-gamma
in G13 versus competing Gs and Go trimers. Count occupied once in each
ligand and receptor total. Bound GDP and GTP follow l12_adrb2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gnao1 import partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidReceptorExchange(Component):
    source = (
        "Q9Y2T6 GO:0004930. doi:10.1038/s41422-024-01044-w GPR55 "
        "ligand recognition and G13 coupling. Assume one LPI per "
        "occupied receptor, 1 T binding at 1 U ligand, 2 T residence. "
        "Borrow beta-gamma association, exchange and intrinsic hydrolysis "
        "scales from l12_adrb2 for comparison only. Restrict to G13. "
        "Closed alpha cohort over the short pulse, no receptor trafficking."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    bg: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    association = parameter(2 / (U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * ligand * receptor,
                 per_cycle=[spend(1, ligand), spend(1, receptor), form(1, occupied)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, ligand), form(1, receptor)])
    assemble = cycle(rate=association * resting * bg,
                     per_cycle=[spend(1, resting), spend(1, bg), form(1, trimer)])
    exchange = cycle(rate=activation * occupied * trimer * donor,
                     per_cycle=[spend(1, trimer), spend(1, donor), form(1, active),
                                form(1, bg), form(1, returned)], publish_extent=True)
    reset = cycle(rate=hydrolysis * active,
                  per_cycle=[spend(1, active), form(1, resting), form(1, phosphate)])


lpi = cell.stock(cytosol, "external_lpi", U)
surface = cell.stock(cytosol, "surface_gpr55", U)
occupied = cell.stock(cytosol, "lpi_gpr55", U)
resting = cell.stock(cytosol, "ga13_gdp", U)
trimer = cell.stock(cytosol, "g13_heterotrimer", U)
active = cell.stock(cytosol, "ga13_gtp", U)
signal = LipidReceptorExchange(ligand=lpi, receptor=surface, occupied=occupied, resting=resting,
                               trimer=trimer, active=active, bg=partner, donor=gtp, returned=gdp,
                               phosphate=phosphate_c)
parts: tuple[Component, ...] = (signal,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (lpi, surface, occupied, resting, trimer, active)}
