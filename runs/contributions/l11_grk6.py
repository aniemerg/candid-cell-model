"""A finite desensitized surface cohort with an ATP cost.

At fixed Gs and beta-gamma input, compare Gs exchange to kinase rate zero.
Surface + endosome + marked receptor is conserved and each mark records one
ATP converted to ADP. Restrict to a pulse before mark removal and sorting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_adrb2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Grk6Mark(Component):
    source = (
        "R03 P43250 270326-7 ATP-dependent kinase. PMC3415961 HEK293 "
        "agonist experiments associate GRK6 with ADRB2 Ser355/356 "
        "phosphorylation and desensitization. Lump the first phosphate "
        "on this region and rapid arrestin-mediated uncoupling. Complete "
        "loss of Gs exchange per marked receptor is a limiting assumption. "
        "Assume effective rate matches 0.5/T basal entry at unit kinase "
        "and ATP, with joint access capped at twice this combined demand."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    mark = cycle(rate=rate * kinase * receptor * atp,
                 per_cycle=[move(1, receptor, marked), move(1, atp, adp)],
                 publish_extent=True)


kinase = cell.stock(cytosol, "membrane_active_grk6", U)
marked = cell.stock(cytosol, "adrb2_surface_grk6_phosphorylated", U)
reaction = Grk6Mark(kinase=kinase, receptor=surface, marked=marked, atp=atp_c, adp=adp_c)
supply = synthesis(kinase, 0.1 * U / T, source="Assume replacement at unit surface kinase.")
loss = degradation(kinase, 0.1 / T, source="Assume ten T mean active enzyme lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {kinase: 1 * U, marked: 0 * U}
