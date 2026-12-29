"""PMID 37673336, GPR114 autoproteolysis and tethered agonism.
Follow a new precursor cohort in place of direct mature input.
Use the higher l12_adgrg5 signaling form as exposed CTF equivalent
without attributing splice efficacy differences to cleavage. Compare
Gs exchange and adrenergic competition at equal precursor. Count NTF
and CTF together until separation, then track NTF independently of
free, Gs-bound and retired CTF.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l12_adgrg5 import start as forms
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gpr114Processing(Component):
    source = (
        "Assume 1 T effective self-cleavage during maturation. Keep "
        "noncovalent association until a 2 T mean separation under "
        "permissive surface presentation. Lump delivery into this delay. "
        "Buffer water and omit re-association during Gs signaling."
    )
    precursor: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    cleavage = parameter(1 / T, nonnegative=True)
    separation = parameter(0.5 / T, nonnegative=True)
    cut = flow(source=precursor, target=paired, rate=cleavage * precursor)
    reveal = cycle(rate=separation * paired,
                   per_cycle=[move(1, paired, exposed), form(1, released)], publish_extent=True)


exposed = next(s for s in forms if s.key.endswith(".adgrg5_higher_surface"))
precursor, paired, released = (
    cell.stock(cytosol, "adgrg5_higher_" + name, U)
    for name in ("uncleaved", "ntf_ctf", "released_ntf")
)
parts: tuple[Component, ...] = (
    Gpr114Processing(precursor=precursor, paired=paired, released=released, exposed=exposed),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, paired: 0 * U, released: 0 * U}
