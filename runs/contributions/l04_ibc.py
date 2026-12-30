"""CPX-8065 and PMID 25599396. Human Aquarius enters the
spliceosome in a pentamer and provides a scaffold. Resolve
one copy of each protein. Pool partner recruitment into one
effective association without assigning an order. Preserve the
initial preassembled cohort. Compare limiting XAB2 at equal
AQR input for PRP2 reservation and branch exposure. Count each
subunit once in active IBC and all reserved stages through
post-B-act. l04_priming owns assembled loss and ATP use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_priming import aqr
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class IntronBindingAssembly(Component):
    source = (
        "Assume a 1 T scaffold association at saturating partners. "
        "Independent partner half responses at 0.1 U, one T of "
        "incoming supply. Effective saturation avoids fifth-order "
        "growth and implies no five-body collision."
    )
    scaffold: Stock = reads_amount(U)
    znf830: Stock = reads_amount(U)
    xab2: Stock = reads_amount(U)
    isy1: Stock = reads_amount(U)
    ppie: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    recruit = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=recruit * scaffold * (znf830 / (0.1 * U + znf830)) * (xab2 / (0.1 * U + xab2))
             * (isy1 / (0.1 * U + isy1)) * (ppie / (0.1 * U + ppie)),
        per_cycle=[spend(1, scaffold), spend(1, znf830), spend(1, xab2),
                   spend(1, isy1), spend(1, ppie), form(1, assembled)], publish_extent=True,
    )


proteins = tuple(cell.stock(nucleus, "free_" + name, U)
                 for name in ("aqr", "znf830", "xab2", "isy1", "ppie"))
scaffold, znf830, xab2, isy1, ppie = proteins
parts: tuple[Component, ...] = (
    IntronBindingAssembly(scaffold=scaffold, znf830=znf830, xab2=xab2, isy1=isy1,
                          ppie=ppie, assembled=aqr),
)
for subunit in proteins:
    parts += (
        Access(pool=subunit).named("ibc_access_" + subunit.key.replace(".", "_")),
        synthesis(subunit, 0.1 * U / T, source="Redirect prior effective IBC supply to each partner."),
        degradation(subunit, 0.1 / T, source="Borrow assembled IBC lifetime of 10 T."),
    )
start: dict[Stock, Quantity] = {s: 0 * U for s in proteins}


# XAB2 (UniProt Q9HCS7, GO:0071007) supplies the nucleus pool read by IntronBindingAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_xab2 = measured_lifetime("XAB2", xab2)
parts = life_xab2.renew(parts)
start.update(life_xab2.start)
expression_birth = expression_sources.replace_supply(
    parts, "XAB2", life_xab2.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
