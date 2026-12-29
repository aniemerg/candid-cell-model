"""P80192. Competing input to the neuronal MKK4 pool.

Durkin et al. as summarized in PMC2931609 support MKK4 as a human
MLK1 substrate in vitro. PMID 11325962 values in UniProt (62 µM ATP,
7 µM myelin basic protein) do not give an MKK4 concentration response.
Use the existing illustrative MKK4 activation scale. Each molecule
converted feeds l11_lzk's relay to threonine-primed JNK, which can then
modify MARCKSL1. Only the additional active kinase cohort is supplied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_lzk import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MlkOneActivation(Component):
    source = (
        "Assume MLK1 completes two transfers per MKK4, lumping both "
        "at 0.5 U/T with 1 U each ATP, resting substrate and enzyme. "
        "Phosphates retained on MKK4. LZK competes for the same substrate."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=activity * kinase * substrate * atp,
        per_cycle=[move(1, substrate, product), move(2, atp, adp)],
        publish_extent=True,
    )


mlk1 = cell.stock(cytosol, "active_map3k9", U)
reaction = MlkOneActivation(kinase=mlk1, substrate=resting, product=active, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction, Access(pool=resting).named("resting_mkk4_access"),
    synthesis(mlk1, 0 * U / T, source="Conditional active kinase pulse."),
    degradation(mlk1, 0.1 / T, source="Borrow LZK mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {mlk1: 0 * U}
