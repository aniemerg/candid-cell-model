"""Zinc loading in the secretory pathway limits CA IV dehydration.

Reactome R-HSA-1237059 "CA4:Zn2+ dehydrates HCO3- to CO2" (human release 99,
Erythrocytes take up oxygen and release carbon dioxide) names the catalyst as
the zinc-loaded enzyme. Both catalytic directions are already in l11_ca4,
which asks what limits the step: its answer was an optional pulse of enzyme
that arrives already "zinc-loaded" by assumption, with no metal accounting.
The limiting partner the event names is that metal, and this module supplies
it, so the holoenzyme that l11_ca4 reads now has to be made from an apo chain
and a zinc ion.

Measured: UniProt P22748 assigns one catalytic Zn per CA IV chain, the
canonical three-histidine alpha carbonic anhydrase site, so one zinc per
unit here. CA IV is a GPI-anchored ectoenzyme that reaches the outer face
through the secretory pathway, so its metal comes from the early secretory
lumen rather than from the bath; the donor is the Golgi zinc pool l11_znt5
declares and fills through the ZnT5/ZnT6 pair (PMID 19759014 for the human
heterodimer in the early secretory pathway), which is also how l11_znt5
metalates TNAP and how l11_znt7 adds to it. Borrowed: the 1 T loading
timescale at unit zinc that l11_znt5 uses for the TNAP site, applied here to
a one-zinc site, so the two secretory metalloenzymes load on one scale.
Assumed: 0.1 U/T effective delivery of apo chains and a 10 T apo lifetime,
matching the surface lifetime l11_ca4 already borrows for the mature enzyme;
these absorb transcription, translation, GPI attachment and transit, none of
which are modelled for this enzyme. Also assumed: loading is irreversible on
this timescale, as in l11_znt5, and the folded apo chain is competent to
bind metal without a chaperone.

What another component sees. Apo CA IV now competes with apo TNAP in
l11_znt5, and with the ZIP13 return route of l11_zip13 that pulls zinc back
to the cytosol, for the same luminal pool. Holding zinc back therefore
lowers mature surface CA IV, which lowers both the hydration and the
dehydration flows in l11_ca4, and the dehydration product is the
extracellular CO2 pool that l08b_rhag_co2 and l08b_aqp1_co2 now carry across
the membrane for CA1 and CA3 to rehydrate inside. So secretory zinc supply
reaches the cytosolic bicarbonate of l11_aqp6 through three modules. In the
other direction, the extracellular bicarbonate of l02_slc4a7 that AE3 and
NBCn1 move is the substrate whose dehydration this step limits.

Two ownership changes this makes, deliberately. The zero-rate optional
synthesis l11_ca4 placed on its own holo stock is removed there, so the
holoenzyme has one producer, the metalation below; l11_ca4 keeps its
degradation and its allocation-free single draw. And `golgi_zinc` is spent
by l11_znt5's own metalation, by l11_zip13's return route and now by this
one with no policy at all, so its single proportional policy is added in
l11_znt5, with its declaration. Nothing of that pool is declared here.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ca4 import enzyme as holo
from runs.contributions.l11_znt5 import lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarbonicAnhydraseMetalation(Component):
    source = (
        "R-HSA-1237059 names CA4:Zn2+ as the catalyst. UniProt P22748 "
        "gives one catalytic zinc per chain, so one zinc per unit, against "
        "the two per TNAP site in l11_znt5. Borrow that module's 1 T "
        "loading at unit zinc and its irreversible treatment over a pulse. "
        "The metal is consumed and the mature chain carries it; retirement "
        "of mature enzyme in l11_ca4 takes the zinc with it and does not "
        "return it to the lumen, as for TNAP there. Assumed rate form."
    )
    apo: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    metalate = cycle(
        rate=loading * apo * zinc,
        per_cycle=[move(1, apo, mature), spend(1, zinc)],
        publish_extent=True,
    )


apo = cell.stock(cytosol, "golgi_apo_ca4", U)
route = CarbonicAnhydraseMetalation(apo=apo, zinc=lumen, mature=holo).named(
    "l08b_ca4_metalation"
)
parts: tuple[Component, ...] = (
    route,
    # Apo chains are drawn by metalation and by retirement at once, so this
    # new stock gets its one policy here, with its declaration.
    Access(pool=apo).named("golgi_apo_ca4_access"),
    synthesis(apo, 0.1 * U / T,
              source="Assume effective delivery of folded apo chains to the secretory lumen."),
    degradation(apo, 0.1 / T,
                source="Borrow the 10 T lifetime l11_ca4 uses for the mature surface enzyme."),
)
start: dict[Stock, Quantity] = {apo: 0 * U}
