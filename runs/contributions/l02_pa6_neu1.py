"""Human-GEM MAR07576. CTSA is protective, NEU1 hydrolyzes caps.
PMID 38147151 supports CTSA-dependent NEU1 arrival and lysosomal
activation. Select post-delivery reassociation of one NEU1 with a
CTSA:GLB1 site from l09_ctsa, not a whole oligomer stoichiometry.
Assume permissive acidity, prior CTSA-assisted import and no free
NEU1 activity. PMID 3149519 supports an early reducing-end cut.

At matched PA6-Asn compare SLC17A5 substrate and GLB1 allocation
with and without delivered NEU1. Active retains one of each enzyme.
Debit one reducing GlcNAc, two Neu5Ac and two Gal from each chain
before the existing Hex B route. Retain two terminal GlcNAc and
one reducing GlcNAc there. No assignment of antenna preference.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_hexb_arms import two
from runs.contributions.l02_pa6_aga import glycan
from runs.contributions.l03_ctbs import Chitobiase, active as ctbs, lumen
from runs.contributions.l05_slc17a5 import lumen as sialic
from runs.contributions.l09_ctsa import LysosomalProtection, paired, sugar, lysosome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ComplexTrimming(Component):
    source = (
        "Assume both active sites see this soluble chain. Share the "
        "l09_ctsa 1/T turnover per site across first and second cuts "
        "of the same sugar, counting exposed ends at a 1 U midpoint. "
        "Use sialic-first ordering. Water and acidity buffered."
    )
    enzyme: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _scale = turnover * enzyme / (half + 2 * double + single)
    first = cycle(rate=_scale * 2 * double,
                  per_cycle=[move(1, double, single), form(1, sugar)], publish_extent=True)
    second = cycle(rate=_scale * single,
                   per_cycle=[move(1, single, product), form(1, sugar)], publish_extent=True)


free, active, capped, mono, galactosylated, last = states = tuple(
    cell.stock(lysosome, name, U) for name in (
        "available_neu1", "ctsa_glb1_neu1_site", "pa6_gn1_s2", "pa6_gn1_s1",
        "pa6_gn1_g2", "pa6_gn1_g1",
    )
)
parts: tuple[Component, ...] = (
    LysosomalProtection(inhibitor=free, partner=paired, bound=active).named("neu1_protection"),
    Access(pool=paired).named("ctsa_glb1_neu1_access"),
    Access(pool=free).named("neu1_loading"),
    synthesis(free, 0 * U/T, source="Optional lysosomal NEU1 pulse after assisted import."),
    degradation(free, 0.05/T, source="Borrow free CTSA 20 T lifetime."),
    Chitobiase(enzyme=ctbs, intact=glycan, trimmed=capped, sugar=lumen).named("ctbs_pa6"),
    ComplexTrimming(enzyme=active, double=capped, single=mono, product=galactosylated,
                    sugar=sialic).named("neu1_pa6"),
    ComplexTrimming(enzyme=active, double=galactosylated, single=last, product=two,
                    sugar=sugar).named("glb1_pa6"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_neu1 = measured_lifetime("NEU1", free)
parts = life_neu1.renew(parts)
start.update(life_neu1.start)
