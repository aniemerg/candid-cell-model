"""MAR04442 RHEA:22815. At matched MTHFD1 compare SHMT1 serine
supply and formate loading. Oxidation directs folate toward GART
and supplies NADPH to FASN. Reduction supplies TYMS and MTHFR.
Either way preserve total folate, bound C1 and NADP(H). The existing
methenyl pool connects MTHFS and FTCD to this reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import methylene
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_mthfs import methenyl, mthfd1
from runs.contributions.l09_turnover import Access


class FolateRedox(Component):
    source = (
        "P11586. PMID 34845393 hepatic serine tracing supports oxidative "
        "MTHFD1 flux. PMC4437664 models NADPH-dependent reduction downstream "
        "of formate. Keep existing ligase and cyclohydrolase. Assume dilute "
        "dehydrogenase loads, no channeling, buffered H+ and symmetric "
        "1/T turnover at unit inputs, hence a unit apparent equilibrium "
        "quotient pending local free-cofactor data."
    )
    sites: Stock = reads_amount(U)
    ene: Stock = reads_amount(U)
    enyl: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    equilibrium = parameter(1, within=(0.001, 1000))
    oxidize = cycle(rate=activity * sites * ene * oxidized,
                    per_cycle=[move(1, ene, enyl), move(1, oxidized, reduced)],
                    publish_extent=True)
    reduce = cycle(rate=activity * sites * enyl * reduced / equilibrium,
                   per_cycle=[move(1, enyl, ene), move(1, reduced, oxidized)],
                   publish_extent=True)


route = FolateRedox(sites=mthfd1, ene=methylene, enyl=methenyl, oxidized=nadp, reduced=nadph)
parts: tuple[Component, ...] = (route, Access(pool=methenyl).named("cytosolic_methenyl_access"))
start: dict[Stock, Quantity] = {}
