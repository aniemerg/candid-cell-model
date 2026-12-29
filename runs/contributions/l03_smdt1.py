"""R-HSA-9839053 Q9H4I9 PMIDs 27642048 and 28396416. Free
inner membrane EMRE is a substrate for m-AAA protease. Select
the mixed AFG3L2:SPG7 cohort. Compare incorporation into a finite
MICU-regulated pore cohort lacking one EMRE per assembly unit.
This bookkeeping choice does not fix native EMRE stoichiometry.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_micu1 import pore as awaiting_sensor
from runs.contributions.l03_afg3l2_capture import OrphanCapture
from runs.contributions.l03_spg7 import active
from runs.contributions.l03_uniporter import channels
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class EMREAssembly(Component):
    source = (
        "Assume one final EMRE capture at unit-input 1 T. Only fully "
        "assembled units enter the existing MCU uptake cohort here. "
        "No change to baseline channel gating or survival."
    )
    free: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=association * free * pore,
                     per_cycle=[spend(1, free), spend(1, pore), form(1, ready)], publish_extent=True)


free, held, pore, retired = (
    cell.stock(matrix, name, U) for name in (
        "free_emre", "spg7_afg3l2_bound_emre", "mcu_micu_waiting_emre", "retired_emre",
    )
)
# Borrow orphan CO1 capture and minimum ATP cost for mixed protease.
capture = OrphanCapture(protease=active, chain=free, bound=held, retired=retired,
                        atp=atp_m, adp=adp_m, pi=phosphate).named("spg7_emre_capture")
assembly = EMREAssembly(free=free, pore=pore, ready=channels)
# iScience 23, 101037 (2020). Select a 4:4 structural limit
# for a separate MICU-free cohort. One final EMRE converts a
# three-EMRE pore to a sensor acceptor. Ignore partial channel
# flux here and count only fully regulated uptake downstream.
bare = cell.stock(matrix, "mcu_three_emre_without_micu", U)


class SensorAcceptor(EMREAssembly):
    source = (
        "PMID 32494073. EMRE links pore and MICU1. Assume the "
        "last site fills at the same rate with or without MICUs. "
        "l02_micu1 supplies and consumes the disulfide-linked pair."
    )


parts: tuple[Component, ...] = (
    SensorAcceptor(free=free, pore=bare, ready=awaiting_sensor),
    capture, assembly, Access(pool=active).named("mixed_m_aaa_access"),
    Access(pool=free).named("free_emre_access"), Access(pool=held).named("held_emre_access"),
)
# Replace channel units by pore and free EMRE. Compare matrix Ca entry
# and MRPL32 processing. Free + held + retired + completions counts EMRE.
start: dict[Stock, Quantity] = {x: 0 * U for x in (free, held, pore, retired, bare)}
# With only bare pores, EMRE supply now changes sensor depletion.
# One new EMRE per sensor acceptor including those already paired.
