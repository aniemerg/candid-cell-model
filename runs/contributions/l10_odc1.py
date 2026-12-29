"""ASL-derived arginine can reach spermidine without putrescine import.

With ARG1, AMD1 and SAM available, compare ODC1 turnover on/off and
follow ORC1 exchange and spermidine synthesis. Each ODC1 event divides
five ornithine carbons into four in putrescine and one in CO2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l06_arg1 import ornithine
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_putrescine import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrnithineDecarboxylation(Component):
    source = (
        "Human-GEM MAR03816 upstream ARG1. P11926 EC 4.1.1.17, human "
        "ODC activity PMID 2318872 and liver homodimer PMID 10623504. "
        "Count PLP-loaded active dimers, buffer protons. Assume half "
        "response at 1 U ornithine and 0.5/T per dimer there to allow "
        "competition with ORC1 under its existing allocation."
    )
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    diamine: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    release = cycle(
        rate=turnover * dimer * substrate / (half + substrate),
        per_cycle=[spend(1, substrate), form(1, diamine), form(1, carbon)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_odc1_dimer", U)
odc = OrnithineDecarboxylation(dimer=active, substrate=ornithine, diamine=inside, carbon=gas)
parts: tuple[Component, ...] = (
    # Antizyme capture in l09_oaz1 draws on the same dimers as the loss
    # below, so the pool needs one shared policy.
    Access(pool=active).named("active_odc1_dimer_access"),
    odc,
    synthesis(active, 0.2 * U / T, source="Assume rapid assembly and balanced replacement at 1 U."),
    degradation(active, 0.2 / T, source=(
        "Assume a 5 T lifetime. The antizyme-dependent route it lumped is now "
        "explicit in l09_oaz1, so this stands for the rest; the antizyme pool "
        "there starts at zero, which leaves this comparison unchanged."
    )),
)
start: dict[Stock, Quantity] = {active: 1 * U}
