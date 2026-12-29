"""Resolve a finite cohort upstream of the existing assembly-ready scaffold.

R03 Q9H7H0 rows 688059-60 (mtSSU assembly, IDA), 688050-51 (Fe-S
binding, IDA) and 688002 (NOT methyltransferase, IDA). Human HEK293F
cryo-EM intermediates in https://doi.org/10.1038/s41586-022-05621-0
place METTL17 on immature particles obstructing premature mRNA binding.
Track one factor per occupied particle. Collapse subsequent rearrangements
and departure into one transition. Ordering relative to individual protein
insertions is unresolved here. Scaffold records competence for the existing
lumped assembly step, without prescribing the physical order of insertion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mrps10 import scaffold
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ParticleMaturation(Component):
    source = (
        "Q9H7H0 and human mtSSU intermediates cited above. Assume a conserved "
        "pool of cluster-loaded METTL17 over the pulse, ignoring new import, "
        "loss and cluster exchange. Assume similar binding and release times "
        "at 1 U factor, each on the 1 T scale of the shared assembly step."
    )
    factor: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * factor * immature,
        per_cycle=[spend(1, factor), spend(1, immature), form(1, bound)],
    )
    release = cycle(
        rate=completion * bound,
        per_cycle=[spend(1, bound), form(1, factor), form(1, ready)],
        publish_extent=True,
    )


factor = cell.stock(matrix, "holo_mettl17", U)
immature = cell.stock(matrix, "pre_mettl17_particle", U)
bound = cell.stock(matrix, "mettl17_particle", U)
maturation = ParticleMaturation(factor=factor, immature=immature, bound=bound, ready=scaffold)
parts: tuple[Component, ...] = (maturation,)
# Existing cohort starts ready. A separate pulse can instead enter upstream.
# A quarter-unit of factor lets repeated use contribute to a unit pulse.
start: dict[Stock, Quantity] = {factor: 0.25 * U, immature: 0 * U, bound: 0 * U}
