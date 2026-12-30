"""TAT competes with YARS1 and BBOX1 and supplies glutamate to VGLUT1.

P17735 GO:0004838 and GO:0030170. Human UniProt P17735 Function
reports reverse activity in vitro. Use both directions with retained
PLP-loaded enzyme and count one amino group transferred in either case.
Assume equal low-occupancy coefficients as an uncalibrated reference,
giving no net conversion at equal amounts in the absence of competition.
Use a half-pool per T at unit amounts and a combined 2/T exit ceiling.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l08_vglut1 import glutamate


class TyrosineTransfer(Component):
    source = "P17735 EC 2.6.1.5. Assume rapid exchange of enzyme-bound intermediates."
    enzyme: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    hpp: Stock = reads_amount(U)
    forward = parameter(0.5 / (U * U * T), nonnegative=True)
    reverse = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    tyr_access = share(tyr, capacity=ceiling * tyr, grant=proportional)
    keto_access = share(keto, capacity=ceiling * keto, grant=proportional)
    donate = cycle(
        rate=forward * enzyme * tyr * keto,
        per_cycle=[spend(1, tyr), spend(1, keto), form(1, glutamate), form(1, hpp)],
        publish_extent=True,
    )
    accept = cycle(
        rate=reverse * enzyme * glutamate * hpp,
        per_cycle=[spend(1, glutamate), spend(1, hpp), form(1, tyr), form(1, keto)],
        publish_extent=True,
    )


tat = cell.stock(cytosol, "active_tat", U)
hpp = cell.stock(cytosol, "hydroxyphenylpyruvate", U)
transfer = TyrosineTransfer(enzyme=tat, tyr=l_tyr, keto=keto, glutamate=glutamate, hpp=hpp)
# TAT forms a 2-chain enzyme. Mature TAT counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
tat_assembly = homomer(
    "TAT", cytosol, tat, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P17735 (TAT), RHEA:15093. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(tat_assembly.chain, 0.1 * U / T, source="Assume steady supply at 1 U PLP-loaded TAT.")
loss = degradation(tat, 0.1 / T, source="Assume slow loss over a 10 T lifetime.")
parts: tuple[Component, ...] = (
    transfer, supply, loss,
    # HPD in l05_hpd and the MDH1 side reduction of l03_mdh1_aromatic both
    # draw on this ketoacid; l10_kmtb only reads it.
    Access(pool=hpp).named("cytosolic_hydroxyphenylpyruvate_access"),
)
# Follow newly formed keto product.
start: dict[Stock, Quantity] = {tat: 1 * U, hpp: 0 * U}
parts = (*parts, *tat_assembly.parts)
start.update(tat_assembly.start)
