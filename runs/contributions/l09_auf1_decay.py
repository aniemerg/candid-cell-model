"""R-HSA-450466 and PMIDs 10205060, 11842200. Resolve one
possible coupled turnover route with separate RNA hydrolysis.
Reactome returns 12 Ub while R-HSA-450580 adds four. Assume
eight additional transfers before processing rather than creating
Ub upon release. This is a bookkeeping hypothesis, with no chain
topology or obligatory length inferred. Compare available donor
packages and occupied proteasome slots with FOS input held fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_dcp2 import Decapping, dcp2, are_body, cap
from runs.contributions.l09_auf1_fos import tagged, AufTransfer, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import free
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetramerRemoval(Component):
    source = (
        "Assume one proteasome slot serially processes four AUF1 "
        "equivalents in 4 T, with complete ubiquitin recovery and "
        "a capped message made accessible to DCP2. Track body "
        "equivalents as in ARE decay, tail shortening implicit."
    )
    occupied: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    completion = parameter(0.25 / T, nonnegative=True)
    process = cycle(rate=completion * occupied,
                    per_cycle=[spend(1, occupied), form(1, available), form(4, peptides),
                               form(12, ub), form(1, message)], publish_extent=True)


extra = tuple(cell.stock(cytosol, f"fos_auf1_tetramer_{n}ub", U) for n in range(5, 13))
stages = (tagged, *extra)
occupied = cell.stock(cytosol, "proteasome_auf1_tetramer_fos", U)
peptides = cell.stock(cytosol, "auf1_peptide_equivalents", U)
message = cell.stock(cytosol, "auf1_released_fos_for_decapping", U)
parts: tuple[Component, ...] = (
    *(AufTransfer(prior=a, donor=donor, following=b).named(f"auf1_tag_{i}")
      for i, (a, b) in enumerate(zip(stages, extra), 5)),
    Delivery(extracted=stages[-1], available=free, occupied=occupied).named("deliver_auf1"),
    TetramerRemoval(occupied=occupied, available=free, peptides=peptides, ub=ubiquitin, message=message),
    Decapping(enzyme=dcp2, capped=message, body=are_body, cap=cap).named("auf1_fos_decapping"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*extra, occupied, peptides, message)}
