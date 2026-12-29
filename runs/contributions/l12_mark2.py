"""Q7KZI7. PMC3064137 summarizes mammalian PAR1/MARK2-dependent
PAR3 Ser144 and Ser885 modification. PMID 14653998 supports epithelial
14-3-3 binding. Assume one YWHAB binding unit per modified PAR3 from
the RNA-adaptor pool as an illustrative isoform.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_polarity import cortex, par3
from runs.contributions.l04_brf1_ywhab import AdaptorProtection, ywhab
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PolarityExclusion(Component):
    source = (
        "Lump two transfers into a single release with one limiting "
        "ATP encounter. Assume 1/T marking at unit kinase and ATP, "
        "0.5/T effective dephosphorylation of free modified PAR3 and "
        "2/T joint access. Borrow l04_brf1_ywhab capture and release. "
        "Bound scaffold stays unavailable to the Par6 route."
    )
    enzyme: Stock = reads_amount(U)
    cortical: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sites = share(cortical, capacity=limit * cortical, grant=proportional)
    marks = share(marked, capacity=limit * marked, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    modify = cycle(rate=transfer * enzyme * cortical * atp,
                   per_cycle=[move(1, cortical, marked), move(2, atp, adp)], publish_extent=True)
    restore = cycle(rate=recovery * marked, per_cycle=[move(1, marked, mobile), form(2, pi)])


enzyme = cell.stock(cytosol, "active_cortical_mark2", U)
marked = cell.stock(cytosol, "diphospho_par3", U)
held = cell.stock(cytosol, "diphospho_par3_ywhab", U)
reaction = PolarityExclusion(enzyme=enzyme, cortical=cortex, marked=marked, mobile=par3,
                             atp=atp_c, adp=adp_c, pi=phosphate_c)
binding = AdaptorProtection(available=ywhab, substrate=marked, protected=held).named("par3_ywhab")
parts: tuple[Component, ...] = (
    reaction, binding,
    synthesis(enzyme, 0 * U / T, source="Optional epithelial kinase pulse."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T mean active lifetime."),
)
# Count both new scaffold states with PAR3 and two phosphates, held with YWHAB.
start: dict[Stock, Quantity] = {enzyme: 0 * U, marked: 0 * U, held: 0 * U}
