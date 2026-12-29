"""Hepatic ER glucose cycling with G6PT, H6PD and ADPGK.

Compare a 1 U active G6PC1 pulse with the reference at fixed cytosolic
G6P and lumenal glucose. Track Pi export via G6PT and NADPH production
via H6PD. Every hydrolysis retains one hexose and frees one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_minpp1 import pi
from runs.contributions.l10_adpgk import g6p, glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucoseRelease(Component):
    source = (
        "P35575 RHEA:16689 ER lumen, buffered water. PMC11789071 "
        "purified human G6PC1-ALFA Km 1.04 ± 0.15 mM. Assume 1 mM/U "
        "for local G6P. No mass-to-U or assay time mapping, so choose "
        "1/T maximal turnover to approach ADPGK flux at unit inputs. "
        "Share substrate with H6PD above two pool equivalents per T."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(sugar, capacity=limit * sugar, grant=proportional)
    half = parameter(1.04 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    hydrolysis = cycle(
        rate=turnover * enzyme * sugar / (sugar + half),
        per_cycle=[move(1, sugar, free), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_g6pc1", U)
release = GlucoseRelease(enzyme=active, sugar=g6p, free=glucose, phosphate=pi)
supply = synthesis(active, 0 * U / T, source="Optional hepatic cohort with no ongoing supply.")
loss = degradation(active, 0.1 / T, source="Borrow ADPGK mean lifetime of 10 T.")
# OPEN DECISION. l07_ncoa2_g6pc translates this enzyme from its own message, and a translated
# product may not also have an effective supply (runs.protein_turnover.check_owners). The
# effective supply is therefore left out of the cell, and with it the basal delivery that
# l07_g6pc_tcf19 set through it. Restoring basal G6PC1 means moving it onto transcription.
parts: tuple[Component, ...] = (release, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
