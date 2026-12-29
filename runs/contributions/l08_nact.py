"""Q86YT5 RHEA:65664. Optional neuronal NaCT at the NAALAD2 boundary.
PMID 30054523, wild-type human NaCT in HEK293, citrate Km 1439 µM.
Use 1.439 U at 1 mM/U as in SLC35G1. The local extracellular pool is
distinct from intestinal serosal and divalent luminal citrate. Assume
released citrate is trivalent under the buffered extracellular pH.
Do not convert mass-normalized Vmax to a per-site turnover.

At fixed beta-citrylglutamate input compare ACLY use and Na pump
recovery with and without NaCT. Each uptake moves four sodium and
one citrate into cytosol. NAALAD2 supply minus uptake gives net bath
citrate change.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_slc25a1 import citrate_c
from runs.contributions.l09_naalad2 import citrate
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nact(Component):
    source = (
        "Borrow NaDC1 sodium midpoint 3 U and Hill slope 2 independently "
        "of the NaCT coupling number. Assume saturated 1/T turnover as "
        "for SLC35G1. Short inward pulse at fixed voltage."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    km = parameter(1.439 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    _sodium = no * no / (no * no + 9 * U * U)
    uptake = cycle(rate=maximum * carrier * _sodium * bath / (bath + km),
                   per_cycle=[move(1, bath, inside), move(4, no, ni)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc13a5", U)
route = Nact(carrier=carrier, bath=citrate, inside=citrate_c, no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Conditional neuronal membrane pulse."),
    degradation(carrier, 0.1 / T, source="Borrow NaDC1 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
