"""PMID 26485573 and UniProt Q9HCH0: CEP169/NCKAP5L dimerization
and tubulin association support bundling. Compare centrosomal
occupancy and soluble dimer recovery as partition varies. Two CEP169
chains per paired state and one lattice subunit per engaged arm.
Bound lattice is protected from the shared shrinkage route until
release. No direct tubulin hydrolysis by CEP169.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep169 import mobile, polymer
from runs.contributions.l12_misp import RootletBundle
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CepPair(Component):
    source = (
        "Assume reversible pairing outside the centrosome with 1 T "
        "fractional depletion at 1 U and 2 T residence, limiting "
        "centrosomal recruitment to unpaired chains."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bind = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=bind * chain * chain, per_cycle=[spend(2, chain), form(1, pair)])
    split = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(2, chain)])


class LatticeBundle(RootletBundle):
    source = (
        "Use MISP sequential bridge kinetics by analogy, 1/(U T) "
        "per lattice encounter, 2 T single and 4 T bridge residence. "
        "Assume distinct microtubules within reach and count one "
        "alpha-beta dimer equivalent at each contact."
    )


pair, single, bundle = (cell.stock(cytosol, "cep169_" + name, U)
                        for name in ("dimer", "dimer_lattice", "bundle"))
parts: tuple[Component, ...] = (
    CepPair(chain=mobile, pair=pair),
    LatticeBundle(unit=pair, polymer=polymer, single=single, bridge=bundle),
    *(Access(pool=s).named("cep169_" + name + "_access")
      for s, name in ((mobile, "mobile"), (pair, "pair"), (single, "single"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, single, bundle)}
