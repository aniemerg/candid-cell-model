"""Q9UJY1 HSPB8. Which client waits on the HSPB8:BAG3 pool?

PMID 18006506 (HEK293, HeLa): HSPB8 forms a stable complex with
BAG3, described as two HSPB8 per BAG3, and its activity toward a
misfolding client depends on that complex and on macroautophagy.
PMID 20060297 (muscle): BAG3, HSC70, HSPB8, CHIP and p62 dispose of
strain-damaged filamin by chaperone-assisted selective autophagy.

Client: mobile muscle FLNC dimer after mechanical unfolding. Strain
is a conditional input at zero. One chaperone unit holds one damaged
dimer, and with HSC70 present passes it to a p62 cluster. The unit
is then free again and the cargo follows the shared LC3 lipidation
and lysosomal fusion route. More strain removes FLNC dimers from
sarcoglycan, myopodin and plectin contacts and competes for p62,
charged LC3, phagophore PE and lysosomal fusion capacity.

One unit is 2 HSPB8 with 1 BAG3. BAG3 has no stock of its own
here. Hepatocytes hold 5.76e4 total HSPB8 copies per cell (PMID
35579278, estimated median of 3), a total that sets neither the
complexed fraction nor a muscle amount and is not converted to U.
Refolding and return of filamin is not reported in these sources
and is left out, so every released client here is degraded.
Count FLNC dimers across mobile, strained, held, clustered, closed
and delivered forms, and p62 once per clustered or later cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l03_sqstm1 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dnm1 import hspa8
from runs.contributions.l12_flnc import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FilaminStrain(Component):
    source = (
        "PMID 20060297 mechanical tension as the damage input. A "
        "first-order hazard on mobile dimers, zero without strain. "
        "No force law or unfolding rate is assigned."
    )
    intact: Stock = reads_amount(U)
    strained: Stock = reads_amount(U)
    strain = parameter(0 / T, nonnegative=True)
    unfold = flow(source=intact, target=strained, rate=strain * intact, publish_total=True)


class CasaSorting(Component):
    source = (
        "Assumed rates, none measured. Unit encounter and 2 T "
        "unproductive residence as for other holdase contacts here. "
        "HSC70 is read with a 1 U half-response and retained. Its "
        "ATP cycle, CHIP ubiquitin transfer and BAG3 ubiquitination "
        "are lumped into the 1/(U T) handoff to p62. The chaperone "
        "unit leaves before closure and p62 travels with cargo."
    )
    chaperone: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=capture * chaperone * damaged,
                 per_cycle=[move(1, damaged, held), spend(1, chaperone)])
    drop = cycle(rate=off * held,
                 per_cycle=[move(1, held, damaged), form(1, chaperone)])
    sort = cycle(rate=handoff * held * adaptor * hsc / (half + hsc),
                 per_cycle=[move(1, held, cargo), spend(1, adaptor), form(1, chaperone)],
                 publish_extent=True)


free, strained, held, cluster, closed, delivered = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_hspb8_bag3", "strained_flnc_dimer", "hspb8_bag3_strained_flnc",
        "sqstm1_casa_flnc", "closed_sqstm1_casa_flnc", "lysosome_delivered_casa_flnc",
    ))
parts: tuple[Component, ...] = (
    Access(pool=free).named("l02_hspb8_bag3_access"),
    Access(pool=held).named("l02_hspb8_held_flnc_access"),
    FilaminStrain(intact=dimer, strained=strained).named("l02_flnc_strain"),
    CasaSorting(chaperone=free, damaged=strained, held=held, hsc=hspa8,
                adaptor=receptor, cargo=cluster).named("l02_hspb8_casa_sorting"),
    ph.Expansion(catalyst=ph.active, cargo=cluster, charged=ph.charged,
                 lipid=ph.lipid, closed=closed).named("l02_casa_flnc_expansion"),
    ph.AutophagicDelivery(
        closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered, outer=ph.outer,
        available=lys.ready, spent=lys.spent,
    ).named("l02_casa_flnc_delivery"),
    synthesis(free, 0.05 * U / T, source="Assume balanced supply of complexed units at 1 U."),
    degradation(free, 0.05 / T, source="Assume a 20 T free lifetime. Held units are protected."),
)
start: dict[Stock, Quantity] = {free: 1 * U, **{s: 0 * U for s in states[1:]}}
