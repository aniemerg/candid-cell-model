"""R-HSA-174070, association of Cdh1 with the APC/C. This cell loads
Cdh1 only by exchange: l09_fzr1 takes a competent APC/C:CDC20 complex
and swaps CDC20 for FZR1 in one lumped step. The coactivator-free core
of l09_cdc27 was available only to CDC20, through APC1 priming
(l09_anapc1) and the CDC20 loading there, even though FZR1 returns to
that same pool after its autoubiquitination (l09_fzr1_auto). This adds
the direct association, so the two coactivators compete for one core.

The free partner that becomes limiting is the coactivator-free APC/C
core. The competing reactions that see it: CDC20 loading and APC1 loop
priming, so Cdh1 taken on here is a complex that CDC20 cannot activate
for securin and early cyclin B disposal (l09_securin, l09_ccnb1).
Downstream of the complex formed, the active APC/C:FZR1 of l09_fzr1
tags late cyclin B and Aurora A, and autoubiquitinates its own
coactivator, returning the core.

Count one core and one FZR1 per active complex, in both totals. The
exchange route stays as it is: a core follows one path or the other.
Reactome lists the whole subunit set; this cell counts the core as one
assembled unit, as l09_cdc27 does, without resolving subunits.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_cdc27 import ready
from runs.contributions.l09_fzr1 import active, fzr1


class DirectLoading(Component):
    source = (
        "R-HSA-174070 with PMID 10793135 as its reference, as recalled "
        "and not re-read here: Cdh1 associates with the APC/C when CDK "
        "activity falls, and the two coactivators bind the same core. "
        "No association rate is reported. Borrowed: the 1/(U T) "
        "switching rate of the CoactivatorSwitch in l09_fzr1, so the "
        "direct and exchange routes load Cdh1 at the same scale per "
        "unit of partner. Assumed: binding is effectively irreversible "
        "at low CDK activity, as that module assumes for the exchange, "
        "and no phosphorylation gate is applied to FZR1 here, since "
        "the competent pool it draws on already stands for the "
        "dephosphorylated form."
    )
    core: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=binding * core * coactivator,
                 per_cycle=[spend(1, core), spend(1, coactivator), form(1, loaded)],
                 publish_extent=True)


# No new stock. The core keeps its owner (l09_cdc27), where its policy is
# added with this change, and competent FZR1 and the active complex keep
# l09_fzr1 with the policies there.
parts: tuple[Component, ...] = (
    DirectLoading(core=ready, coactivator=fzr1, loaded=active).named("l06_apc_fzr1_direct_loading"),
)
start: dict[Stock, Quantity] = {}
