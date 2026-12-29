"""Q2NKX8 RHEA:13065. PMC7851874 reports mitotic redistribution
of SUMO2/3 conjugates including TOP2A and requirements for PICH
SUMO binding and translocase activity. Assume the PIAS4-tagged
cohort is chromosome-accessible and temporarily shielded from
SENP2 during PICH binding. Return remodeled dimers to the same
accessible inventory, retaining the tag. No deconjugation by PICH.
Compare SRBD1 access to free TOP2A after editing. Include one PICH,
one dimer and one SUMO in each encounter. One representative ATP
step per encounter, with travel distance unresolved and water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_top2a_pias4 import held2, held3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PichResidence(Component):
    source = __doc__ + " Assume 1 T capture and passage at unit inputs, fast nucleotide exchange."
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * enzyme * tagged,
                 per_cycle=[move(1, tagged, bound), spend(1, enzyme)])
    release = cycle(rate=passage * bound * atp,
                    per_cycle=[move(1, bound, tagged), form(1, enzyme),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(nucleus, "active_ercc6l", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("ercc6l_access"),
    synthesis(active, 0 * U / T, source="Optional mitotic PICH pulse."),
    degradation(active, 0.05 / T, source="Assume free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
for number, tagged in ((2, held2), (3, held3)):
    bound = cell.stock(nucleus, f"pich_sumo{number}_top2a", U)
    start[bound] = 0 * U
    parts += (
        Access(pool=tagged).named(f"sumo{number}_top2a_access"),
        PichResidence(enzyme=active, tagged=tagged, bound=bound,
                      atp=atp_c, adp=adp_c, pi=phosphate_c).named(f"pich_sumo{number}"),
    )
