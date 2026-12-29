"""O15540 FABP7 (B-FABP) carries free DHA and arachidonate.

PMID 10854433 (Balendiran 2000), calorimetry on recombinant human
B-FABP: Kd 28 to 53 nM for n-3 acids including DHA and for oleate,
115 to 206 nM for the n-6 acids linoleate and arachidonate, weak
binding of saturated acids. PMID 20834042 (Mita 2010, U87 glioma
cells): DHA binds FABP7 and sequesters it in the nucleus.
Reactome R-HSA-9016751 (mouse radial glia): Fabp7 expression is
raised by NOTCH1 and NOTCH3 through an Rbpj site.

Cargo enters from the free DHA and arachidonate pools owned by
l11_alox12 and returns to them on release. Held acid is not free,
so ALOX12, the maresin branch and the other arachidonate users see
less substrate while carrier is loaded. DHA-loaded FABP7 moves
reversibly to the nucleus, which withdraws carrier from cytosolic
arachidonate. Any nuclear handoff to PPAR-gamma or RXR is left
unresolved here. It is not zero in cells.

Supply follows the existing NICD1-RBPJ-MAML1 complex, so there is
no carrier without Notch activity. PMID 9375786 found the message
abundant in fetal brain and scarce in other tissues.

Compare free acids and ALOX12 products at equal acid pulses with
and without Notch-driven FABP7. Each loaded carrier counts once
toward FABP7 and once toward its acid. Implemented, not exercised.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l05_notch3 import complexed
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_alox12 import acid as arachidonate, dha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis, degradation


class NotchCarrierSupply(Synthesis):
    source = (
        "Reactome R-HSA-9016751, mouse radial glia, transferred to "
        "human as a direction. Assume half-maximal delivery at 1 U "
        "nuclear NICD1-RBPJ-MAML1 and a 0.1 U/T ceiling. The rate "
        "absorbs transcription, export, translation and folding. "
        "The complex is read and not consumed."
    )
    protein: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    rate = parameter(0.1 * U / T, nonnegative=True)
    produce = flow(source=external("implicit_protein_supply"), target=protein,
                   rate=rate * activator / (1 * U + activator), publish_total=True)


class PolyunsaturatedCarrier(Component):
    source = (
        "PMID 10854433 and 20834042. Measured: the Kd ranges, about "
        "fourfold tighter for DHA than arachidonate. Assumed: one acid "
        "per carrier, equal 1/(U T) on-rates so the ratio sits in the "
        "off-rates (0.25/T and 1/T), 0.5/T nuclear entry of the DHA "
        "form and 0.25/T return. No direct membrane uptake is assigned "
        "to FABP7. Oleate binding is measured but not wired here."
    )
    apo: Stock = reads_amount(U)
    n3: Stock = reads_amount(U)
    n6: Stock = reads_amount(U)
    with_n3: Stock = reads_amount(U)
    with_n6: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    n3_off = parameter(0.25 / T, nonnegative=True)
    n6_off = parameter(1 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    back = parameter(0.25 / T, nonnegative=True)
    take_n3 = cycle(rate=association * apo * n3,
                    per_cycle=[move(1, apo, with_n3), spend(1, n3)], publish_extent=True)
    give_n3 = cycle(rate=n3_off * with_n3,
                    per_cycle=[move(1, with_n3, apo), form(1, n3)])
    take_n6 = cycle(rate=association * apo * n6,
                    per_cycle=[move(1, apo, with_n6), spend(1, n6)], publish_extent=True)
    give_n6 = cycle(rate=n6_off * with_n6,
                    per_cycle=[move(1, with_n6, apo), form(1, n6)])
    enter_nucleus = flow(source=with_n3, target=nuclear, rate=entry * with_n3, publish_total=True)
    leave_nucleus = flow(source=nuclear, target=with_n3, rate=back * nuclear)


apo = cell.stock(cytosol, "apo_fabp7", U)
with_dha = cell.stock(cytosol, "fabp7_docosahexaenoate", U)
with_aa = cell.stock(cytosol, "fabp7_arachidonate", U)
nuclear = cell.stock(nucleus, "nuclear_fabp7_docosahexaenoate", U)
supply = NotchCarrierSupply(protein=apo, activator=complexed).named(
    "synthesis_" + apo.key.replace(".", "_"))
loss = degradation(apo, 0.1 / T, source="Assume 10 T apo lifetime. Loaded carrier is protected.")
parts: tuple[Component, ...] = (
    PolyunsaturatedCarrier(apo=apo, n3=dha, n6=arachidonate, with_n3=with_dha,
                           with_n6=with_aa, nuclear=nuclear).named("l08_fabp7_carrier"),
    Access(pool=apo).named("l08_fabp7_apo_access"),
    supply,
    loss,
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, with_dha, with_aa, nuclear)}
