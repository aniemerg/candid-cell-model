"""Q14978. PMID 26399832, human neural crest differentiation and
doi:10.7554/eLife.35407 support KBTBD8-dependent monoubiquitination
after multisite CK2 phosphorylation. Accept only prephosphorylated
substrate pulses. Use the l09_spop paired scaffold convention and
unit-input 1/T assembly and tagging. Here each nuclear donor package
delivers just one ubiquitin. Ligase is reusable, both clients draw
on the same donor pool. No separate Treacle platform synthesized.
Count a tagged copy of each in an assembled Pol I modification platform.
Use these inputs in place of supplying pretagged adaptors directly.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_tcof1 as platform
from runs.contributions.l09_spop import Assembly, Tagging, core_n, nuclear_donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


adaptor = cell.stock(nucleus, "kbtbd8_competent_sets", U)
active = cell.stock(nucleus, "active_cul3_kbtbd8", U)
nolc1 = cell.stock(nucleus, "ck2_primed_nolc1", U)
tcof1 = cell.stock(nucleus, "ck2_primed_tcof1", U)
parts: tuple[Component, ...] = (
    Assembly(core=core_n, adaptor=adaptor, active=active).named("assemble_kbtbd8"),
    synthesis(adaptor, 0 * U / T, source="Conditional KBTBD8 pulse only."),
    degradation(active, 0.1 / T, source="Borrow SPOP-like intact ligase retirement."),
    Tagging(ligase=active, donor=nuclear_donor, client=nolc1,
            tagged=platform.nolc1).named("monoub_nolc1"),
    Tagging(ligase=active, donor=nuclear_donor, client=tcof1,
            tagged=platform.treacle).named("monoub_tcof1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, active, nolc1, tcof1)}
