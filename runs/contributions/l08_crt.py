"""P48029 RHEA:71831. Human CRT in COS-7 cells (PMID 7945388)
yielded creatine Km 14.9 µM. At the MCT12 bath scale of 1 mM/U this
is 0.0149 U. Keep separate from the discordant 77 mM record. Use
the existing nonpolarized surface scenario with both carriers.

Na-independent MCT12 can return creatine to the bath while CRT draws
it inward. Follow CKB phosphorylation and sodium pump demand together.
Include bath, free and phosphorylated creatine and any mitochondrial
shuttle cohort when counting creatine equivalents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_creatine import outside, creatine
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CreatineSymport(Component):
    source = (
        "Assume maintained inward drive, one effective Na occupancy "
        "factor for the two transported ions and 3 U ion half-scales. "
        "Borrow MCT12 1/T turnover and two-pool access ceiling."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    km = parameter(0.0149 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bath, capacity=limit * bath, grant=proportional)
    _ions = no / (no + 3 * U) * co / (co + 3 * U)
    uptake = cycle(rate=maximum * carrier * _ions * bath / (bath + km),
                   per_cycle=[move(1, bath, inside), move(2, no, ni), move(1, co, ci)],
                   publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc6a8", U)
route = CreatineSymport(carrier=carrier, bath=outside, inside=creatine, no=sodium_out,
                        ni=sodium_in, co=chloride_out, ci=chloride_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Surface pulse only."),
    degradation(carrier, 0.1 / T, source="Borrow TauT 10 T surface residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
