"""Mitotic sister centromere resolution through SUMO1-TOP2A.

Reactome R-HSA-5228525 and PMID 18394993 (mouse cells) motivate
RANBP2-dependent centromere targeting. Count TOP2A dimers, assuming
one SUMO1 on one subunit licenses the whole dimer. During the mitotic
pulse treat the former pore E3 and UBC9 supply as accessible and use
the nuclear index for chromosome-bound material. Borrow l08_hnrnpc
transfer and editing coefficients, with pooled isopeptidase access.
Resolve only the SUMO-dependent component of strand passage. A cohort
of final links is distinct from protein-mediated STAG2 cohesion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_hnrnpc import PoreSumoylation, protease, ranbp2
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CentromereResolution(Component):
    source = (
        "PMC2918885 describes two ATP binding sites per type II enzyme. "
        "Assume productive turnover hydrolyses both ATP and resolves one "
        "last link per pair. Assume independent sites at 1 U half occupancy "
        "and mean 1 T resolution at 1 U tagged enzyme and saturating ATP."
    )
    localized: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    resolved: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    passage = parameter(1 / (U * T), nonnegative=True)
    _site = atp / (atp + 1 * U)
    resolve = cycle(
        rate=passage * localized * linked * _site * _site,
        per_cycle=[move(1, linked, resolved), move(2, atp, adp), form(2, pi)],
        publish_extent=True,
    )


dimer = cell.stock(nucleus, "mitotic_top2a_dimers", U)
marked = cell.stock(nucleus, "centromeric_sumo1_top2a", U)
linked = cell.stock(nucleus, "sister_centromere_last_link", U)
resolved = cell.stock(nucleus, "decatenated_centromere_pairs", U)
targeting = PoreSumoylation(
    ligase=ranbp2, protease=protease, client=dimer, tagged=marked,
    donor=charged, e2=free, sumo=released,
).named("ranbp2_top2a")
resolution = CentromereResolution(
    localized=marked, linked=linked, resolved=resolved, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    targeting, resolution,
    synthesis(dimer, 0 * U / T, source="Optional mitotic cohort only."),
    degradation(dimer, 0.02 / T, source="Borrow 50 T pore lifetime for untargeted enzyme."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dimer, marked, linked, resolved)}
