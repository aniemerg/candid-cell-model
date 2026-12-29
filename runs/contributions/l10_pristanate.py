"""MAR03386 RHEA:44019. At matched (2S)-yielding HACL1 input,
compare ER aldehyde delivery and HSD17B4 NAD availability. Each net
oxidation retains one C19 and reduces one local NAD. No direct credit
to AMACR before CoA activation. Count both aldehydes and free acids.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_hsd17b4 import nad, nadh
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pristanal import internal
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LocalOxidation(Component):
    source = (
        "Reactome R-HSA-389609, PMID 11341778. Conditional peroxisomal "
        "ALDH3A2-2 dimer distinct from ER enzyme. Assume access to local "
        "NAD as in GEM and borrow ER 1 U midpoint and dilute NAD scale. "
        "Retain GEM reverse term but leave it off by default because the "
        "reported oxidation does not establish reduction of a free acid. "
        "Buffer protons and water."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    forward = parameter(1 / (U * T), nonnegative=True)
    reverse = parameter(0 / (U * T), nonnegative=True)
    oxidize = cycle(rate=forward * enzyme * oxidized * aldehyde / (1 * U + aldehyde),
                    per_cycle=[move(1, aldehyde, acid), move(1, oxidized, reduced)], publish_extent=True)
    reduce = cycle(rate=reverse * enzyme * reduced * acid / (1 * U + acid),
                   per_cycle=[move(1, acid, aldehyde), move(1, reduced, oxidized)], publish_extent=True)


active = cell.stock(peroxisome, "aldh3a2_isoform2_dimer", U)
acid = cell.stock(peroxisome, "pristanate_2s", U)
parts: tuple[Component, ...] = (
    LocalOxidation(enzyme=active, aldehyde=internal, acid=acid, oxidized=nad, reduced=nadh),
    Access(pool=internal).named("peroxisomal_pristanal_access"),
    Access(pool=nadh).named("peroxisomal_nadh_access"),
    synthesis(active, 0 * U / T, source="Optional mature isoform 2 pulse."),
    degradation(active, 0.05 / T, source="Assume HACL1 lifetime. Gene-level hours do not resolve isoform."),
)
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U}
