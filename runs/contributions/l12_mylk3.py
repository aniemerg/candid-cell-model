"""Q32MK0 RHEA:22004, PMID 18202317. Interpret cardiac light-chain
phosphorylation as increased head recruitment at permissive thin units.
Track one Ser15 per MYL2 independently of Ca loading. No change to
calcium affinity assumed. Use an active cardiac kinase input with
upstream regulation implicit. No skeletal MYLPF included.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import heads, permissive
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VentricularMark(Component):
    source = (
        "Assume phosphorylation slow relative to calcium exchange, "
        "0.1/T at unit kinase and ATP. Track marked as a subset of the "
        "fixed 1 U light-chain cohort. Assume 20 percent more encounters "
        "at full marking, counting only the increment over l01_cardiac "
        "0.7/(U² T). Ignore dephosphorylation during this early pulse."
    )
    enzyme: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    motors: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    increment = parameter(0.14 / (U * U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * enzyme * atp * unmarked,
                 per_cycle=[move(1, atp, adp), move(1, unmarked, marked)], publish_extent=True)
    extra = cycle(rate=increment * motors * exposed * marked * atp,
                  per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_mylk3", U)
unmarked = cell.stock(cytosol, "myl2_ser15_open_sites", U)
marked = cell.stock(cytosol, "myl2_ser15_phosphate", U)
reaction = VentricularMark(enzyme=enzyme, unmarked=unmarked, marked=marked,
                           motors=heads, exposed=permissive, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0 * U / T, source="Optional ventricular kinase pulse."),
    degradation(enzyme, 0.01 / T, source="Borrow 100 T cardiac head lifetime."),
)
# Match total Ser15 capacity to l01_myl2 total sites when varying the cohort.
# Marked counts phosphate only. Calcium and MYL2 remain in l01_myl2.
start: dict[Stock, Quantity] = {enzyme: 0 * U, marked: 0 * U, unmarked: 1 * U}
