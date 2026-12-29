"""Cytosolic ER face. Compare added PIGY at equal core and PI input.

Follow l02_glycan.transfer and UDP reuse. Include PI captured and delivered by PITPNA in the PI balance,
and count each free subunit cohort plus assembled complex. No direct jump
from the first precursor to late GPI transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pitpna import er_pi as pi
from runs.contributions.l02_glycan import donor, udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GpiInitiation(Component):
    source = (
        "Q3MUY2 rows 458321-22, IDA and IPI. PMID 16162815 human Daudi "
        "cells retain a six-component core without PIG-Y. Model one PIG-Y "
        "per preformed core and catalytic activity only after recruitment. "
        "EC 2.4.1.198. Borrow unit-input transfer scale from ER synthesis "
        "and share donor through l02_dolichol. Assume reversible assembly "
        "faster than transfer and stable total proteins over the pulse."
    )
    pigy: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    # PITPNA and glycan initiation compete for the same ER lipid.
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    binding = parameter(2 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * pigy * core,
        per_cycle=[spend(1, pigy), move(1, core, enzyme)], publish_extent=True,
    )
    dissociate = cycle(
        rate=turnover * enzyme,
        per_cycle=[form(1, pigy), move(1, enzyme, core)], publish_extent=True,
    )
    transfer = cycle(
        rate=activity * enzyme * sugar * acceptor,
        per_cycle=[move(1, acceptor, product), move(1, sugar, released)], publish_extent=True,
    )


pigy = cell.stock(cytosol, "er_free_pigy", U)
core = cell.stock(cytosol, "er_gpi_gnt_core", U)
active = cell.stock(cytosol, "er_active_gpi_gnt", U)
product = cell.stock(cytosol, "er_glcnac_pi", U)
initiation = GpiInitiation(pigy=pigy, core=core, enzyme=active, acceptor=pi,
                           product=product, sugar=donor, released=udp)
parts: tuple[Component, ...] = (initiation,)
# Synthetic matched protein pools. Add PI explicitly to the comparison.
start: dict[Stock, Quantity] = {pigy: 0.5 * U, core: 0.5 * U, active: 0 * U, product: 0 * U}
