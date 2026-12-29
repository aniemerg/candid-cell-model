"""CaM-calcineurin restores dimer-competent EB3.

PMID 23159740 reports a Ser162 switch, calcineurin association
and reduced dimer stability upon phosphorylation in human endothelial
models. Assume the shared mobile PPP3CB-CaM cohort is accessible and
an initial phosphorylated chain pulse wholly dissociated. No new kinase
or VE-cadherin response inferred. Ignore rephosphorylation in the pulse.

Replace one EB3 dimer input by two marked chains. Compare TTBK2 and
CLIP recruitment across calcium-dependent phosphatase availability.
Count one phosphate per chain until reset, then two chains per free
or occupied dimer in addition to unassembled material.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_tau_calcineurin import TauRecovery, mobile, phosphate_c
from runs.contributions.l12_mapre3 import eb3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EbRecovery(TauRecovery):
    source = "Borrow calcineurin low-load 1/(U T) transfer to water with buffered solvent."


class EbDimer(Component):
    source = "Assume 1 U/T stable assembly at 2 U dephosphorylated chains."
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    binding = parameter(0.25 / (U * T), nonnegative=True)
    pair = cycle(rate=binding * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)],
                 publish_extent=True)


marked = cell.stock(cytosol, "mapre3_ps162_chain", U)
chain = cell.stock(cytosol, "mapre3_recovered_chain", U)
parts: tuple[Component, ...] = (
    EbRecovery(enzyme=mobile, substrate=marked, free=chain, pi=phosphate_c),
    EbDimer(chain=chain, dimer=eb3),
)
start: dict[Stock, Quantity] = {marked: 0 * U, chain: 0 * U}
