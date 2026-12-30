"""One matrix fatty-acid elongation step that frees an ACP for MCAT.

R03 Q9NWU1 rows 718608 and 718618-19 (IDA). The human mitochondrial
synthase structures in PMID 17242430 support a C6 substrate preference.
Track a finite hexanoyl-ACP pulse. The C8 product is still a beta-keto
thioester requiring downstream processing before octanoyl transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mcat import free, malonyl
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ACPCondensation(Component):
    source = (
        "Q9NWU1 GO:0004315. Collapse transient acyl enzyme formation and "
        "decarboxylation. The primer carrier returns free while the malonyl "
        "carrier holds product. Assume dilute reactants and one condensation "
        "per 2 T at unit stocks, comparable to matrix citrate formation."
    )
    enzyme: Stock = reads_amount(U)
    primer: Stock = reads_amount(U)
    extender: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=activity * enzyme * primer * extender,
        per_cycle=[spend(1, primer), spend(1, extender), form(1, released),
                   form(1, product), form(1, gas)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_oxsm", U)
hexanoyl = cell.stock(matrix, "hexanoyl_acp", U)
keto = cell.stock(matrix, "three_oxooctanoyl_acp", U)
condensation = ACPCondensation(enzyme=active, primer=hexanoyl, extender=malonyl,
                               released=free, product=keto, gas=co2)
supply = synthesis(active, 0.05 * U / T, source="Assume steady supply of imported active OXSM.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative PDK4 lifetime of 20 T.")
parts: tuple[Component, ...] = (condensation, supply, loss)
# Match the initial free carrier cohort with one distinct loaded primer cohort.
start: dict[Stock, Quantity] = {active: 1 * U, hexanoyl: 1 * U, keto: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_oxsm = measured_lifetime("OXSM", active)
parts = life_oxsm.renew(parts)
start.update(life_oxsm.start)
