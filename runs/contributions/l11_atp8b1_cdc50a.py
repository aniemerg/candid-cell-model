"""Assemble ATP8B1 with CDC50A and let the finished pump reach the surface.

CPX-6282 (Complex Portal, human, ECO:0000353) gives one ATP8B1 (O43520)
with one CDC50A (Q9NV96). Its references PMID 27458383, 20961850, 26567335
and 30509129 come from the packet; the one used here is

  PMID 20961850 (Bryde, Hennrich, Verhulst, Devaux, Lenoir, Holthuis,
  J Biol Chem 2010 285:40562-40572): CDC50 proteins are critical subunits
  of the human class-1 P4-ATPases, and ATP8B1 needs CDC50A to leave the
  ER and reach the plasma membrane. That is the limiting-component result
  this module codes.

Which component is limiting. CDC50A, the pool l08_atp10a declares as
er_available_cdc50a. It rests at 0 U with an optional ER supply, carries
the one allocation policy l08_atp10d gave it, and is already drawn by
ATP10A, ATP10D, ATP11A, ATP11B, ATP11C, ATP8A2 and ATP10B. Adding ATP8B1
puts one more claim on that cohort, so a run that supplies CDC50A has to
divide it, and the ER-free ATP8B1 cohort of l11_cdc50b is what limits the
pairing from the other side.

What competing assembly draws from the same stock. l11_cdc50b pairs the
same er_free_atp8b1 with CDC50B on PMC3000991 and exports that complex by
the same COPII route. The two pairings now compete for the pump chain, and
both compete with every other cargo for the shared coat pool of l11_copii.
Nothing here says either accessory subunit is exclusive; PMID 20961850
reports CDC50A as the one that permits ER exit, and l11_cdc50b's own source
reports CDC50B-dependent ATP8B surface localization, so both routes stand
and the comparison between them is the point.

What the completed assembly does. It becomes surface_active_atp8b1, the
pump l04_atp8b1 uses to flip exoplasmic phosphatidylcholine inward, one ATP
to ADP and one phosphate per flip, against the shared cytosolic ATP pool.
So more completed complex means more inner-leaflet PC and a larger ATP
debit, and less free CDC50A for the other flippases.

The effective supply it replaces. l04_atp8b1 supplies 0.1 U/T of finished
surface pump, which absorbs assembly, ER exit and delivery for its
reference cohort. This route resolves those steps, so a run using it sets
that supply to 0 rather than counting both, the same instruction l11_cdc50b
records for its own cohort.

Counts. Each paired, COPII, outbound and Golgi state holds one ATP8B1 and
one CDC50A and counts in both balances, and the CDC50A stays with the pump
through delivery and surface retirement, as l08_atp10a counts it.

Values. Measured: the 1:1 stoichiometry from CPX-6282 and the CDC50A
requirement for ER exit (PMID 20961850, human cells); no rate constant for
the pairing or the exit is given there. Borrowed: 1/(U T) pairing at unit
ER chains from the CDC50B pairing in l11_cdc50b, which l08_atp10a uses too;
the shared COPII budding and 2 T Golgi dispatch from l11_copii, as
l11_cdc50b uses them for ATP8B1; surface retirement and the PC flip laws
stay l04_atp8b1's. Assumed: the pair is stable from the ER to the surface
with no exchange of accessory subunit, as both existing routes assume; no
unpaired ATP8B1 export, which is the content of the measured requirement;
the new states start at 0 U, so the default cell is unchanged until an ER
cohort is supplied.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_copii as coat
from runs.contributions.l04_atp8b1 import active
from runs.contributions.l08_atp10a import partner as cdc50a
from runs.contributions.l11_cdc50b import CdcPairing, one as atp8b1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaPairing(CdcPairing):
    source = (
        "CPX-6282 one ATP8B1 with one CDC50A, and PMID 20961850 for the "
        "CDC50A requirement in ER exit. Keep the l11_cdc50b assumptions: "
        "one accessory subunit per ER pump chain, 1/(U T) effective "
        "encounter, stable through trafficking, no unpaired export. No "
        "association constant is reported for this pair."
    )


er, loaded, outbound, golgi = (
    cell.stock(cytosol, stage + "_atp8b1_cdc50a", U)
    for stage in ("er", "copii", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    AlphaPairing(accessory=cdc50a, pump=atp8b1, paired=er).named("cdc50a_atp8b1"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("atp8b1_cdc50a_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=active).named("atp8b1_cdc50a_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, golgi)}
