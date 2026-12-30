"""At fixed total active helicase vary its eIF4A2 fraction and follow
recognition on two template classes. Count each scanning particle in one
exit only, hydrolyzing one shared ATP per successful passage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l06_linear as linear, l06_cp_loop as loop
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeScanning(Component):
    source = (
        "Q14240 RHEA:13065 and PMID 8521730. DOI 10.1038/s41423-024-01234-x "
        "discusses eIF4F exchange and distinct mammalian isoform roles. "
        "Restrict to a pulse of initiation-competent eIF4A2. Assume "
        "rapid exchange and match eIF4A1 effective scanning efficiency "
        "at 1 U ATP and helicase. No claim that native cellular pools "
        "are interchangeable. Allow two competing unit requests per T."
    )
    enzyme: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scanning, capacity=ceiling * scanning, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    advance = cycle(rate=activity * enzyme * scanning * atp,
                    per_cycle=[move(1, scanning, recognized), move(1, atp, adp),
                               form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "initiation_competent_eif4a2", U)
supply = synthesis(active, 0 * U / T, source="Optional helicase pulse.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T lifetime from eIF4A1.")
parts: tuple[Component, ...] = (supply, loss, *(
    AlternativeScanning(enzyme=active, scanning=path.scanning, recognized=path.recognized,
                        atp=atp_c, adp=adp_c, pi=phosphate_c).named(name)
    for path, name in ((linear, "eif4a2_linear"), (loop, "eif4a2_loop"))
))
start: dict[Stock, Quantity] = {active: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l06_eif4a2_active_access"),
)
