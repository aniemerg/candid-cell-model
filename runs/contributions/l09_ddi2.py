"""Q5TDH0. PMIDs 27528193 and 32521225 support DDI2
processing and a heavily ubiquitylated NFE2L1 substrate.
Use a finite post-extraction, deglycosylated cytosolic cohort
separate from generic ERAD. PMC6982299 motivates competition
with proteasomal loss. Track the C-terminal portion once in
precursor, bound, busy, retired and cleaved populations.
Retain one Ub-chain equivalent per original substrate including
the pair of cleavage products, with distribution unresolved.
No DUB action, automatic transcription or linkage to NRF1 Q16656.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ddi2Capture(InhibitorBinding):
    source = (
        "Assume one protease dimer per substrate and a 2 T "
        "residence. Match 0.5/(U T) proteasome capture. Total "
        "hepatocyte copies (PMID 35579278) do not set active dimers."
    )


class NfeProcessing(Component):
    source = (
        "One effective endoproteolytic cut with buffered water, "
        "1 T cleavage time as for UCHL5. Follow availability of "
        "shared proteasome capacity for other extracted clients."
    )
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    carboxyl: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=turnover * bound,
                per_cycle=[move(1, bound, enzyme), form(1, amino), form(1, carboxyl)], publish_extent=True)


active, eligible, held, amino, carboxyl, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "active_ddi2_dimer", "polyub_extracted_nfe2l1", "ddi2_nfe2l1",
        "nfe2l1_n_terminal", "nfe2l1_c_terminal", "proteasome_nfe2l1", "retired_nfe2l1",
    )
)
parts: tuple[Component, ...] = (
    Ddi2Capture(inhibitor=active, partner=eligible, bound=held, association=0.5 / (U * T)),
    NfeProcessing(bound=held, enzyme=active, amino=amino, carboxyl=carboxyl),
    Delivery(extracted=eligible, available=free, occupied=busy).named("deliver_nfe2l1"),
    Process(bound=busy, free=free, products=retired).named("process_nfe2l1"),
    Access(pool=active).named("ddi2_access"),
    Access(pool=eligible).named("extracted_nfe2l1_access"),
    Access(pool=held).named("ddi2_nfe2l1_access"),
    synthesis(active, 0 * U / T, source="Optional assembled DDI2 pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T free lifetime from UCHL5."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carboxyl).named("bl_l09_ddi2_carboxyl_access"),
)
