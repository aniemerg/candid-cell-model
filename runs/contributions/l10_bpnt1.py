"""At fixed sulfate uptake, compare ATP consumption by PAPSS1 and
SULT2B1 transfer across BPNT1 PAPS turnover. A complete APS/PAPS
cycle retains one sulfate and one adenylate while ATP becomes ADP
and Pi. No Golgi PAPS is used.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_slc13a1 import aps
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_sult2b1 import paps
from runs.contributions.l12_bpnt1 import active, ip2, pap


class PapsHydrolysis(Component):
    source = (
        "O95861 MAR04187 inferred by similarity. Mammalian BPntase "
        "PMID 10224133 3'-phosphate removal, borrow 0.5 micromolar "
        "Km at 1 micromolar/U, buffered water and Mg. Assume PAP and "
        "IP2 compete at l12_bpnt1 1 U scales and dilute PAPS has "
        "negligible effect on those reactions. Assume 0.1/T capacity "
        "for this secondary activity, no specific activity conversion."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    inositol: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    km = parameter(0.5 * U, within=(0.001, 1000))
    _half = km * (1 + (nucleotide + inositol) / (1 * U))
    release = cycle(
        rate=turnover * enzyme * substrate / (substrate + _half),
        per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True,
    )


route = PapsHydrolysis(enzyme=active, substrate=paps, nucleotide=pap, inositol=ip2,
                       product=aps, phosphate=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
