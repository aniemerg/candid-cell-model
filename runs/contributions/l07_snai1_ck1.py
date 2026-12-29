"""Partition incoming SNAI1 between nuclear entry and cytosolic turnover.

OPM-P04264-O95863 misattributes CK1 activity to KRT1. PMID 20305697
supports CK1epsilon priming before GSK3beta and beta-TrCP-dependent
turnover. Use S104 then S100 and S96 (PMID 34681726). Restrict to
an optional degradation-competent cytosolic pulse. Assume commitment
at priming during this window. No effects on already tethered SNAI1
or other nuclear export marks assigned.

At matched SNAI1 input vary CK1epsilon and compare CDH1 occupancy
and PER1 disposal. Each phosphorylation spends one ATP. Count three
phosphates after degron completion through peptide equivalents. Include
unmarked imported chains in the nuclear AJUBA and PRC2 balances.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_btrc as b
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_ck1e import kinase
from runs.contributions.l07_fos_sumo import FosEntry
from runs.contributions.l07_snai1 import factor
from runs.contributions.l12_apc_axin import gsk3, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Snai1Transfer(MitfKinase):
    source = "Borrow MITF stepwise GSK3 scale 1/(U² T) for all three transfers."


class Snai1Recognition(b.PerRecognition):
    source = "Borrow PER1 SCF exchange and one charged E2 package per committed chain."


incoming, one, two, degron, held, tagged, busy, products = (
    cell.stock(cytosol, "snai1_" + key, U)
    for key in ("incoming", "s104p", "s104p_s100p", "three_p", "btrc", "tagged", "proteasome", "peptides")
)
parts: tuple[Component, ...] = (
    FosEntry(incoming=incoming, free=factor).named("snai1_entry"),
    *(Snai1Transfer(enzyme=e, before=x, after=y, atp=atp_c, adp=adp_c).named(f"snai1_mark_{i}")
      for i, (e, x, y) in enumerate(((kinase, incoming, one), (gsk3, one, two), (gsk3, two, degron)))),
    Snai1Recognition(ligase=b.active, client=degron, bound=held, package=b.donor, tagged=tagged),
    b.Access(pool=incoming).named("snai1_incoming_access"),
    b.Access(pool=held).named("snai1_btrc_access"),
    b.Delivery(extracted=tagged, available=b.free, occupied=busy).named("deliver_snai1"),
    b.Process(bound=busy, free=b.free, products=products).named("process_snai1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (incoming, one, two, degron, held, tagged, busy, products)}
