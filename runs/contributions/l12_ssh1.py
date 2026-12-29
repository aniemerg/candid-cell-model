"""Q15569. Close the cofilin-1 Ser3 cycle downstream of l01_tesk1.

PMC2172350 reports approximately tenfold stimulation of full-length
SSH1L cofilin phosphatase activity in vitro by F-actin. Borrow the
fold change only. PMID 17535256 supports direct filament stabilization
as well. Restrict this low-occupancy approximation to the phosphatase
contribution without assigning a net severing rate to SSH1 itself.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_tesk1 import cofilin, marked
from runs.contributions.destinations import filament
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CofilinRecovery(Component):
    source = (
        "Use rapid SSH1 contact at an assumed 1 U polymer half-effect. "
        "At saturation match free TESK1 1/T turnover at unit inputs. "
        "Binding one ACTB equivalent shields cofilin from TESK1 "
        "access. Approximate severing followed by net end loss as "
        "one monomer return with factor recycling, implicit nucleotide "
        "exchange and no fragment length prediction. Borrow 0.6/T "
        "incorporation scale for release."
    )
    phosphatase: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    basal = parameter(0.1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.6 / T, nonnegative=True)
    reset = cycle(rate=basal * phosphatase * inactive * (1 + 9 * polymer / (1 * U + polymer)),
                  per_cycle=[move(1, inactive, free), form(1, pi)], publish_extent=True)
    bind = cycle(rate=capture * free * polymer,
                 per_cycle=[move(1, free, engaged), spend(1, polymer)])
    recycle = cycle(rate=release * engaged,
                    per_cycle=[move(1, engaged, free), form(1, monomer)], publish_extent=True)


active = cell.stock(cytosol, "active_ssh1l", U)
engaged = cell.stock(cytosol, "cofilin1_bound_actb", U)
route = CofilinRecovery(phosphatase=active, inactive=marked, free=cofilin, polymer=filament,
                         engaged=engaged, monomer=actb_protein, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional full-length phosphatase pulse."),
    degradation(active, 0.05 / T, source="Match TESK1 lifetime for an illustrative pulse."),
)
# Compare polymer return over a TESK1 pulse. Include engaged in both
# cofilin and ACTB totals. Net phosphate retention is the change in marked.
start: dict[Stock, Quantity] = {active: 0 * U, engaged: 0 * U}
