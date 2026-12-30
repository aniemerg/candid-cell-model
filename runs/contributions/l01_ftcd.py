"""A formiminoglutamate pulse competes with SHMT1 for cytosolic THF.

Count the intermediate and methenyl product alongside THF and methylene-THF.
Each pulse carbon skeleton also reaches the common glutamate inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l08_slc12a9 import released
from runs.contributions.l08_vglut1 import glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HistidineFolateTransfer(Component):
    source = (
        "O95954 94140 (IDA, cytosol), RHEA:15097 and RHEA:22736. "
        "PMID 15272307, mammalian FTCD structure: one octamer supports "
        "both steps. Count paired domain equivalents on assembled enzyme. "
        "Use a private intermediate to approximate channeling. Assume "
        "forward transfer during a substrate pulse and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    figlu: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    # Borrow SHMT1 transfer scale and THF throughput. Assume a twofold
    # faster downstream step at unit input to represent local availability.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    conversion = parameter(2 / (U * T), nonnegative=True)
    donate = cycle(
        rate=transfer * enzyme * figlu * acceptor,
        per_cycle=[spend(1, figlu), spend(1, acceptor), form(1, glutamate), form(1, intermediate)],
    )
    cyclize = cycle(
        rate=conversion * enzyme * intermediate,
        per_cycle=[spend(1, intermediate), form(1, product), form(1, ammonium)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ftcd_sites", U)
figlu = cell.stock(cytosol, "formiminoglutamate", U)
intermediate = cell.stock(cytosol, "formimino_thf", U)
methenyl = cell.stock(cytosol, "methenyl_thf", U)
route = HistidineFolateTransfer(
    enzyme=active, figlu=figlu, acceptor=thf, glutamate=glutamate,
    intermediate=intermediate, product=methenyl, ammonium=released,
)
supply = synthesis(active, 0.05 * U / T, source="Assume assembly maintains a unit site pool.")
loss = degradation(active, 0.05 / T, source="Assume a 20 T lifetime, five pulse lengths.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, figlu: 0 * U, intermediate: 0 * U, methenyl: 0 * U}


# FTCD (UniProt O95954, RHEA:15097) supplies the cytosol pool read by
# HistidineFolateTransfer.
# Delay cytosolic competence by one effective folding step. Direct one chain to the free
# pool before assembly of 8 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "FTCD", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
