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

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_hnrnpc import PoreSumoylation, protease, ranbp2
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CentromereMetalLoading(Component):
    source = (
        "P11388 PMC2782489 human TOP2A metal sites. Assume tight "
        "sites buffered. Resolve one exchangeable Mg per protomer "
        "in the centromeric dimer with rapid mitotic access to free "
        "cellular Mg. Lump paired occupancy, assume half loading at "
        "the 2 U starting amount and 1 T residence. Assume only "
        "unloaded dimers accessible for SUMO removal during this pulse."
    )
    marked: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * marked * magnesium * magnesium,
                 per_cycle=[move(1, marked, competent), spend(2, magnesium)], publish_extent=True)
    unload = cycle(rate=release * competent,
                   per_cycle=[move(1, competent, marked), form(2, magnesium)])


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
# Compare resolution and ATP demand under matched targeting with
# differing SLC41A1 turnover. Count loaded once in both TOP2A and
# SUMO1, twice in exchangeable Mg. SRBD1 axis sites remain buffered.
loaded = cell.stock(nucleus, "centromeric_sumo1_top2a_two_mg", U)
linked = cell.stock(nucleus, "sister_centromere_last_link", U)
resolved = cell.stock(nucleus, "decatenated_centromere_pairs", U)
targeting = PoreSumoylation(
    ligase=ranbp2, protease=protease, client=dimer, tagged=marked,
    donor=charged, e2=free, sumo=released,
).named("ranbp2_top2a")
resolution = CentromereResolution(
    localized=loaded, linked=linked, resolved=resolved, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    targeting, resolution,
    CentromereMetalLoading(marked=marked, magnesium=mg_in, competent=loaded),
    Access(pool=marked).named("sumo1_top2a_access"),
    synthesis(dimer, 0 * U / T, source="Optional mitotic cohort only."),
    degradation(dimer, 0.02 / T, source="Borrow 50 T pore lifetime for untargeted enzyme."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (dimer, marked, loaded, linked, resolved)}
