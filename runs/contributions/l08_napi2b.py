"""O95436 isoform 1 RHEA:71255. PMID 12488042, human intestinal
NaPi-IIb in hamster fibroblasts. Use paired apparent Km values
106 µM Pi and 34 mM Na, not the separate oocyte pair. Borrow
1 mM/U for external phosphate from NaPi-IIa. Assume an effective
Na activity scale of 34 mM/U in this transporter law only. No
inference of a common physical volume from illustrative amounts.

Compare NT5E-derived Pi reaching the mitochondrial phosphate
carrier with and without intestinal surface NaPi-IIb. One cycle
moves one divalent Pi and three Na inward. One Na/K pump cycle
can remove that sodium and itself releases one cytosolic Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l10_nak import sodium_in, sodium_out, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntestinalPhosphate(Component):
    source = (
        "Assume independent apparent saturation, without deriving a "
        "Hill slope from stoichiometry. Borrow 0.4/T maximal turnover "
        "from NaPi-IIa under short inward drive at fixed voltage."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    maximum = parameter(0.4 / T, nonnegative=True)
    pi_half = parameter(0.106 * U, within=(0.001, 1000))
    na_half = parameter(1 * U, within=(0.001, 1000))
    uptake = cycle(rate=maximum * carrier * external / (pi_half + external) * no / (na_half + no),
                   per_cycle=[move(1, external, internal), move(3, no, ni)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_napi2b", U)
route = IntestinalPhosphate(carrier=carrier, external=phosphate, internal=phosphate_c,
                            no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional enterocyte pulse."),
    degradation(carrier, 0.1 / T, source="Borrow NaPi-IIa free-site lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
