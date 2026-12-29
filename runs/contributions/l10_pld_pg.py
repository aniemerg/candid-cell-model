"""R-HSA-1483142. The same PLD sites put the phosphatidyl group on glycerol.

PLD1 and PLD2 are already in this cell, but only as hydrolases: l01_pld2
and l09_pld1 move inner-leaflet PC to surface phosphatidate and release
choline. The transfer reaction in this event is the other fate of the
same phosphatidyl-enzyme intermediate, with glycerol in place of water,
which yields phosphatidylglycerol and the same choline. Enzyme identity
from the event's own references, verified: Hammond and colleagues 1995,
J Biol Chem 270(50):29640-3, PMID 8530346, human ARF-activated
PC-specific phospholipase D (PLD1); Steed and colleagues 1998, FASEB J
12(13):1309-17, PMID 9761774, characterization of human PLD2 and its
splice variants; and PMID 9140189 for the wider PLD superfamily that
PLD3, PLD4 and PLD6 belong to. Those three are not given sites here:
PLD3 and PLD4 are lysosomal nucleases and PLD6 a mitochondrial
cardiolipin hydrolase, none of them a PC transphosphatidylase.

Assumed, and the replaceable part. The partition between water and
glycerol at the phosphatidyl-enzyme intermediate is not measured in any
of those references, and the transfer reaction is normally demonstrated
with a primary alcohol at concentrations far above physiological
glycerol. The transfer here therefore runs at a tenth of the borrowed
hydrolytic coefficient at saturating glycerol, with a 1 U glycerol
midpoint on the cell's default convention: an explicit guess for a
branch ratio, deliberately a minor one, rather than a measured rate. The
PIP2 requirement, the per-pool activity weights and the 1 U activator
midpoint are inherited from the hydrolysis arms so the two fates of one
enzyme stay on one scale, and no acyl species is resolved.

What another component sees. The substrate is the inner-leaflet PC pool
l04_atp8b1 owns and the activator the PIP2 pool l05_bdkrb2 owns, both
already shared with the hydrolysis arms, so every transfer is one PC
that does not become phosphatidate: PLD-derived PA falls while choline
still returns to the kinases in l06_chkb. The glycerol comes from the
cytosolic pool l01_lipe owns and fills by lipolysis, which makes the
branch conditional on the lipolytic state rather than on a constant.
The product is kept as its own surface pool: the mitochondrial PG
species in l01_serac1 come from CDP-diacylglycerol and are a different
pool, so nothing here implies delivery to them or to cardiolipin.
Implemented and parsed only, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l01_pld2 import active as pld2
from runs.contributions.l04_atp8b1 import inner
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_chkb import choline
from runs.contributions.l09_pld1 import basal, marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Transphosphatidylation(Component):
    source = (
        "R-HSA-1483142 with PMID 8530346 and PMID 9761774 for the two "
        "catalysts. Assume the transfer branch is a tenth of hydrolysis "
        "at saturating glycerol, a 1 U glycerol midpoint, the inherited "
        "1 U PIP2 half-response, retained enzyme and buffered protons. "
        "One PC and one glycerol in, one PG and one choline out."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    half = parameter(1 * U)
    acceptor_half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * active * substrate * permissive / (half + permissive)
        * acceptor / (acceptor_half + acceptor),
        per_cycle=[move(1, substrate, product), spend(1, acceptor), form(1, head)],
        publish_extent=True,
    )


pg = cell.stock(cytosol, "surface_phosphatidylglycerol", U)
parts: tuple[Component, ...] = tuple(
    Transphosphatidylation(active=site, substrate=inner, permissive=pip2, acceptor=glycerol,
                           product=pg, head=choline,
                           activity=weight / (U * T)).named(label)
    # Same per-pool weights as the hydrolysis arms: half for basal PLD1,
    # full for the S505-phosphorylated form and for surface PLD2.
    for site, weight, label in (
        (pld2, 0.1, "l10_pld2_pg_transfer"),
        (basal, 0.05, "l10_pld1_basal_pg_transfer"),
        (marked, 0.1, "l10_pld1_marked_pg_transfer"),
    )
)
# No enzyme supply or loss here: l01_pld2 and l09_pld1 own all three
# pools. No new policy either; inner PC, PIP2, choline and glycerol keep
# the owners and policies they already have.
# Compare PLD-derived phosphatidate with PG formed across a lipolytic
# glycerol rise at matched PC and PIP2.
start: dict[Stock, Quantity] = {pg: 0 * U}
