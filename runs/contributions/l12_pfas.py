"""Consume the FGAR made by l06_mthfs and reuse l05_shmt1 GART.

O15067 GO:0004642 RHEA:17129, UniProt O15067 EC 6.3.5.3 and P22102
GO:0004641 RHEA:23032. One amide nitrogen enters the ring precursor.
Two ATP become two ADP and two phosphate across the two steps. Water
and protons buffered. Assume freely exchanging intermediates and separate
GART domain capacities. No new GART supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_shmt1 import gart
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_mthfs import fgar
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingFormation(Component):
    source = (
        "Assume linear substrate response over the tracer pulse. Match "
        "both steps at 1 T per unit input to expose glutamine limitation "
        "without imposing a slower second reaction."
    )
    synthetase: Stock = reads_amount(U)
    cyclase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    amidation = parameter(1 / (U * U * U * T), nonnegative=True)
    closure = parameter(1 / (U * U * T), nonnegative=True)
    amidate = cycle(
        rate=amidation * synthetase * precursor * gln * atp,
        per_cycle=[move(1, precursor, intermediate), move(1, gln, glu),
                   move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    close_ring = cycle(
        rate=closure * cyclase * intermediate * atp,
        per_cycle=[move(1, intermediate, ring), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


pfas = cell.stock(cytosol, "active_pfas", U)
fgam = cell.stock(cytosol, "fgam", U)
air = cell.stock(cytosol, "aminoimidazole_ribonucleotide", U)
formation = RingFormation(synthetase=pfas, cyclase=gart, precursor=fgar, intermediate=fgam,
                          ring=air, gln=glutamine, glu=glutamate, atp=atp_c, adp=adp_c,
                          pi=phosphate_c)
supply = synthesis(pfas, 0.05 * U / T, source="Assume balanced supply at one active unit.")
loss = degradation(pfas, 0.05 / T, source="Assume 20 T lifetime, slow against ring formation.")
parts: tuple[Component, ...] = (formation, supply, loss)
# Newly produced intermediates only. Supply formyl folate through l06_mthfs.
start: dict[Stock, Quantity] = {pfas: 1 * U, fgam: 0 * U, air: 0 * U}


# PFAS (UniProt O15067, RHEA:17129) supplies the cytosol pool read by RingFormation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PFAS", pfas, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
