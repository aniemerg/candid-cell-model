"""PMID 27871484, human nuclear exosome targeting. Mutually exclusive
MTR4 association with ZFC3H1 or ZCCHC8:RBM7 couples long and short
RNA disposal. Count NEXT per protomer. PABPN1 already binds the RNA
in l04_paxt. Keep nucleolar MTR4 separate. Vary ZFC3H1 supply and
follow NEXT docking at equal short and polyadenylated RNA inputs.
Count MTR4 once in each free, tethered or docked adaptor plus free
helicase. Existing free-complex loss retires the constituent proteins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l04_next as short, l04_paxt as long
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Mtr4Assembly(Component):
    source = (
        "Assume equal 1/(U T) association and stable complexes. At "
        "0.5 U MTR4 and 0.2 U partner recover prior 0.1 U/T per route."
    )
    helicase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=capture * helicase * partner,
                 per_cycle=[move(1, helicase, adaptor), spend(1, partner)], publish_extent=True)


mtr4, zfc3h1, pair = (
    cell.stock(nucleus, name, U) for name in
    ("nucleoplasmic_mtr4", "free_zfc3h1", "zcchc8_rbm7")
)
parts: tuple[Component, ...] = (
    Mtr4Assembly(helicase=mtr4, partner=zfc3h1, adaptor=long.adaptor).named("paxt_assembly"),
    Mtr4Assembly(helicase=mtr4, partner=pair, adaptor=short.adaptor).named("next_assembly"),
    *(part for name, pool, rate in (("mtr4", mtr4, 0.25), ("zfc3h1", zfc3h1, 0.12),
                                    ("zcchc8_rbm7", pair, 0.12))
      for part in (
          Access(pool=pool).named(f"nucleoplasmic_{name}_access"),
          synthesis(pool, rate * U / T, source="Balance initial free turnover and assembly."),
          degradation(pool, 0.1 / T, source="Borrow free NEXT 10 T lifetime."),
      )),
)
start: dict[Stock, Quantity] = {mtr4: 0.5 * U, zfc3h1: 0.2 * U, pair: 0.2 * U}


# ZFC3H1 (UniProt O60293, GO:1990477) supplies the nucleus pool read by Mtr4Assembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ZFC3H1", zfc3h1, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
