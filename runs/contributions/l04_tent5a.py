"""A conditional osteoblast input to the existing procollagen I pathway.

Q96IP4 RHEA:11332. Mouse osteoblast RNA data (PMID 33882302)
support extension and increased expression of Col1a1 and Col1a2.
Extrapolate to a human context with explicitly supplied short-tailed
messages and active TENT5A. Model only a recruitable increment one
adenylate short of an assumed stability threshold. Exclude translation
from this increment before extension. This does not fix endogenous
tail length or imply all collagen translation requires TENT5A.

Compare equal 2:1 transcript inputs at 0.1 and 1 U active enzyme.
Use shared translation and clearance, with ER translocation implicit.
Group two pro-alpha1(I) and one pro-alpha2(I) into one substrate set
before proline hydroxylation. This counts stoichiometry without implying
mature triple helix formation before modification. Each assembly extent
accounts for three translation products. Include both engaged cohorts
in ribosome totals. Each newly eligible template costs one ATP to PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_p4ha2 import precursor
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenExtension(Component):
    source = (
        "Q96IP4. Assume equal access and one extension per enzyme per T "
        "at unit ATP with saturating total RNA. Borrow PAPOLG 1 U half-response."
    )
    enzyme: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _rate = activity * enzyme * atp / (first + second + 1 * U)
    extend1 = cycle(rate=_rate * first,
                    per_cycle=[move(1, first, one), spend(1, atp), form(1, ppi)], publish_extent=True)
    extend2 = cycle(rate=_rate * second,
                    per_cycle=[move(1, second, two), spend(1, atp), form(1, ppi)], publish_extent=True)


class ProcollagenChains(Component):
    source = (
        "Type I heterotrimer, doi:10.1038/s41598-017-16290-9. Assume "
        "1 U/T set formation at 2 U alpha1 and 1 U alpha2 before P4HA."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    association = parameter(0.25 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * first * first * second,
                     per_cycle=[spend(2, first), spend(1, second), form(1, sets)], publish_extent=True)


active = cell.stock(cytosol, "active_tent5a", U)
first, second = (
    tuple(cell.stock(cytosol, gene + "_" + stage, U)
          for stage in ("short_tail", "mrna", "inactive", "ribosomes", "er_chain"))
    for gene in ("col1a1", "col1a2")
)
extension = CollagenExtension(enzyme=active, first=first[0], second=second[0],
                              one=first[1], two=second[1], atp=atp_c, ppi=ppi)
assembly = ProcollagenChains(first=first[4], second=second[4], sets=precursor)
parts: tuple[Component, ...] = (
    extension, assembly,
    synthesis(active, 0 * U / T, source="Only a supplied osteoblast cohort."),
    degradation(active, 0.1 / T, source="Borrow PAPOLG 10 T lifetime."),
    *(rule for gene, (_, message, inactive, engaged, product) in (("col1a1", first), ("col1a2", second))
      for rule in (
          tr.Translation(message=message, free=tr.free, engaged=engaged,
                         product=product).named(gene + "_translation"),
          tr.MessageDecay(message=message, inactive=inactive).named(gene + "_decay"),
      )),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (active, *first, *second)}
