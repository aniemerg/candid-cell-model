"""ATP8B3 reaches the surface only once CDC50A has paired with it.

CPX-6304 (Complex Portal, human, ECO:0005546, inferred) is one ATP8B3
(O60423) with one CDC50A (Q9NV96). Its references PMID 27458383, 20961850,
30509129 and 26567335 come from the packet; the one used here is
PMID 20961850 (Bryde, Hennrich, Verhulst, Devaux, Lenoir, Holthuis, J Biol
Chem 2010 285:40562-40572), which finds CDC50 subunits critical for the
human class-1 P4-ATPases and required for their exit from the ER.

Why this complex and not another. l08_atp8b3 deliberately left it out: it
says not to assume a CDC50A complex or basal delivery, because human
surface delivery is uncertain given the ER localization reported in
expression studies, and it therefore supplies surface_atp8b3 with a pulse
that excludes new delivery. The complex explains that observation rather
than contradicting it. Unpaired ATP8B3 has no exit route here and is
retired in the ER, which is the ER localization those studies see; only the
CDC50A-paired form enters the shared coat route and reaches the surface.
So delivery becomes conditional on CDC50A instead of assumed, and the
existing pulse stays available for a run that wants a surface cohort
without resolving its origin.

Which component is limiting. CDC50A, the er_available_cdc50a pool declared
in l08_atp10a with the single cdc50a_assembly_access policy. It rests at
0 U with an optional ER supply and is already claimed by ATP10A, ATP10D,
ATP11A, ATP11B, ATP11C, ATP8A1, ATP8A2, ATP10B and, since l11_atp8b1_cdc50a,
ATP8B1. ATP8B3 is one more claim on that cohort, and the ER chain declared
here limits the pairing from the other side.

What competing assembly draws from the same stock. Every one of those
pumps, and most directly the ATP8B1 route in l11_atp8b1_cdc50a, which uses
the same pairing law and the same COPII coat pool of l11_copii. The coat
is contested as well, by every cargo that buds through it.

What the completed assembly does. It becomes surface_atp8b3, the cohort
l08_atp8b3 uses to move phosphatidylserine inward across the plasma
membrane, one ATP to ADP and one phosphate per flip, raising the inner PS
that ORP6 and ORP8 read and lowering outer PS, where it competes with the
ATP11A and ATP11C routes on the same leaflets. The direction follows the
hypothesis l08_atp8b3 states from the explicit UniProt reaction rather than
the opposite GO wording; that choice is theirs and is not revisited here.

Counts. Each paired, COPII, outbound and Golgi state holds one ATP8B3 and
one CDC50A and counts in both balances, and the CDC50A stays with the pump
to the surface, as l08_atp10a counts it.

Values. Measured: the 1:1 subunit composition from CPX-6304, inferred
evidence, and the CDC50 requirement for ER exit of class-1 P4-ATPases
(PMID 20961850, human cells); no rate is given for the pairing or the exit,
and the packet carries no ATP8B3 or CDC50A abundance. Borrowed: 1/(U T)
pairing at unit ER chains from l08_atp10a, which l11_cdc50b and
l11_atp8b1_cdc50a also use; the COPII budding and Golgi dispatch of
l11_copii; an orphan lifetime of 0.2/T, half the surface pump lifetime, the
value l11_cdc50b uses for unpaired chains. Assumed: the pair is stable from
the ER to the surface with no exchange of accessory subunit; no unpaired
export, which is the content of the measured requirement and the point of
this module; the ER chain rests at 0 U with an optional supply, so the
default cell is unchanged until a cohort is supplied; CDC50B is not offered
as an alternative partner for this pump, since no evidence for that pairing
was found, so it is unknown here rather than excluded.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l11_copii as coat
from runs.contributions.l08_atp10a import FlippaseAssembly, partner as cdc50a
from runs.contributions.l08_atp8b3 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Atp8b3Assembly(FlippaseAssembly):
    source = (
        "CPX-6304 with PMID 20961850 for the CDC50A requirement in ER "
        "exit. Keep the l08_atp10a assumptions: a dedicated pulse of ER "
        "chains with no exchange with assembled pumps, pairing in 1 T at "
        "unit inputs, and only competent heterodimers entering the common "
        "coat route. No association constant is reported for this pair."
    )


chain, er, loaded, outbound, golgi = (
    cell.stock(cytosol, name, U) for name in (
        "er_atp8b3", "er_atp8b3_cdc50a", "copii_atp8b3_cdc50a",
        "outbound_atp8b3_cdc50a", "golgi_atp8b3_cdc50a",
    )
)
parts: tuple[Component, ...] = (
    Atp8b3Assembly(catalytic=chain, partner=cdc50a, assembled=er).named("cdc50a_atp8b3"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("atp8b3_cdc50a_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=active).named("atp8b3_cdc50a_delivery"),
    synthesis(chain, 0 * U / T, source="Optional folded ER ATP8B3 cohort."),
    # Unpaired pump has no exit; it is retired in the ER, which is the
    # localization the expression studies cited in l08_atp8b3 report.
    degradation(chain, 0.2 / T, source="Borrow the l11_cdc50b orphan lifetime, half the surface pump."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, er, loaded, outbound, golgi)}

parts = (*parts, *shared_draws(chain))
