"""SAFB1 SUMO1 occupancy redistributes the nuclear HDAC3 pulse.

R-HSA-4085347, PMID 21527249. Track K231 and K294 separately in
either order. Assume independent PIAS1 modification, SENP1 removal
and maximal HDAC3 recruitment only after both sites are marked.
Omit residual binding rather than infer a measured threshold. Select
SUMO1-compatible UBC9 and the phospho-SMRT-HDAC3 subset. See l07_safb_paralogs for SUMO2/3. No
direct regulation of a specific promoter. Assume protection from
editing and PP4 while bound, retaining bulk catalytic activity.

With 0.1 U active HDAC3 compare 0 and 0.5 U scaffold. Follow PIAS1
transfer, SENP1 recycling and HDAC3 remaining for the SLC2A4 bridge.
Count the two singles once and double and bound twice in SUMO totals.
Bound retains one SAFB1 and one HDAC3. Scaffold closed over this pulse.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pp4 import hdac3_p, pulse
from runs.contributions.l07_sin3b import acetate
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_pias4 import VhlSumoylation
from runs.contributions.l10_pias1 import pias1
from runs.contributions.l10_senp import senp1
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class SafbTag(VhlSumoylation):
    source = "PMID 21527249. Borrow PIAS1 1/(U² T) rate per free site."


class SafbEdit(Sin3aReset):
    source = "PMID 21527249 identifies SENP1. Borrow 1/(U T) per occupied site."


class SafbRecruitment(NucleosomeContact):
    source = "PMID 21527249. One HDAC3 unit, synthetic 1/(U T) capture and 2 T dwell."


class SafbRemoval(Component):
    source = "Assume the same H3K27ac activity as the PP4 module. Water buffered."
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    erase = cycle(rate=pulse.activity * enzyme * marked,
                  per_cycle=[move(1, marked, plain), form(1, product)], publish_extent=True)


bare, a, b, double, bound = (
    cell.stock(nucleus, f"safb1_{state}", U)
    for state in ("free", "sumo1_k231", "sumo1_k294", "two_sumo1", "two_sumo1_hdac3")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bare, a, b, double, bound)}
edges = ((bare, a), (bare, b), (a, double), (b, double))
parts: tuple[Component, ...] = (
    *(SafbTag(ligase=pias1, donor=charged, discharged=free, client=x, modified=y)
      .named(f"safb_tag_{i}") for i, (x, y) in enumerate(edges)),
    *(SafbEdit(protease=senp1, tagged=y, plain=x, sumo=released)
      .named(f"safb_edit_{i}") for i, (x, y) in enumerate(edges)),
    *(RemodelerAccess(pool=s).named(f"safb_access_{i}") for i, s in enumerate((bare, a, b, double))),
    SafbRecruitment(reader=hdac3_p, free=double, bound=bound),
    SafbRemoval(enzyme=bound, marked=acetylated, plain=unmarked, product=acetate),
)
