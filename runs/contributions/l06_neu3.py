"""R-HSA-1605768, NEU3 cleaves GM3 to lactosylceramide at the plasma
membrane. This cell made Golgi GM3 (l11_b4galnt1) and sent it on to GM2
and GD3, but never to the surface, and its only sialidases were the
lysosomal NEU1 (l02_pa6_neu1) and the GM3 branch of l06_sapb_gm3. NEU3
is the surface one, so this adds the surface pool it works on.

How the step changes what reaches the next stage: surface export and
NEU3 together drain Golgi GM3 away from B4GALNT1, which would have made
GM2 and then GM1, and away from ST8SIA5, which would have made GD3, so
less of the ganglioside series is built when NEU3 is supplied. The
lactosylceramide it makes is internalized into the lysosomal pool that
the GA1, GA2 and saposin B routes also feed, where the GBA1 and GALC
chemistry of this cell continues, and the released sialic acid stays
outside: its re-uptake is not implemented and is left open, not zero.

NEU3 is supplied at zero by default, so the existing ganglioside
comparisons are unchanged until a cohort is supplied.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_gla import laccer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_b4galnt1 import precursor as golgi_gm3
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Gm3Dispatch(SurfaceDelivery):
    source = (
        "Borrow the 0.5/T Golgi dispatch this cell uses for GM1, GM2 "
        "and GA1 surface delivery. Assume the lipid reaches the outer "
        "leaflet with no separate carrier or route selection."
    )


class SurfaceSialidase(Component):
    source = (
        "PMID 10861246 (Wada 2002 and the cloning work on human NEU3, "
        "as recalled and not re-read here) reports a plasma "
        "membrane-associated sialidase active on gangliosides, with "
        "GM3 among its best substrates; no rate usable here. "
        "Borrowed: the 1/T turnover at a 1 U substrate midpoint that "
        "l09_gla and l09_gm1 use for the other glycolipid hydrolases, "
        "and the 0.5/T internalization of l09_ga1 for the product. "
        "Assumed: no activator is needed at the outer leaflet, unlike "
        "the lysosomal routes where GM2A or saposin B present the "
        "lipid; one Neu5Ac per GM3; the enzyme is retained; water and "
        "protons buffered. Whether NEU3 works in cis or in trans is "
        "unresolved and is not represented."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    entry = parameter(0.5 / T, nonnegative=True)
    cleave = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                   per_cycle=[spend(1, substrate), form(1, product), form(1, sugar)],
                   publish_extent=True)
    reclaim = flow(source=product, target=internal, rate=entry * product, publish_total=True)


# Owned here: surface GM3, surface lactosylceramide, outside sialic acid
# and active NEU3. Golgi GM3 keeps its owner (l11_b4galnt1) and its one
# policy (gm3_access in l11_st8sia5); lysosomal lactosylceramide keeps
# l09_gla. Surface GM3 is spent by the cut alone and surface
# lactosylceramide only drains inward, so neither needs a policy.
surface = cell.stock(cytosol, "surface_gm3", U)
product = cell.stock(cytosol, "surface_lactosylceramide", U)
sugar = cell.stock(cytosol, "outside_neu5ac", U)
active = cell.stock(cytosol, "surface_active_neu3", U)
parts: tuple[Component, ...] = (
    Gm3Dispatch(arrived=golgi_gm3, exposed=surface).named("l06_neu3_gm3_dispatch"),
    SurfaceSialidase(enzyme=active, substrate=surface, product=product, sugar=sugar,
                     internal=laccer).named("l06_neu3_surface_cleavage"),
    Access(pool=active).named("l06_neu3_active_access"),
    synthesis(active, 0 * U / T, source="Optional surface NEU3 cohort. No Translation makes it yet."),
    degradation(active, 0.05 / T, source="Borrow the 20 T surface lifetime used for LIPH and PLPP2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, product, sugar, active)}
