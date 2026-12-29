"""Put the event's other WNT ligands on the exosome route, through the
R-SNARE that limits it, and into the MVB cargo RAB27B delivers.

R-HSA-3781941 (Reactome human release 99, in R-HSA-3238698 WNT ligand
biogenesis and trafficking) secretes WNTs on exosomes, with WLS Q5T9L3
and WNT1 P04628, WNT10A Q9GZT5, WNT11 O96014, WNT16 Q9UBV4 and WNT2
P09544 all input and output. The route exists in this cell for WNT3A
only: l11_wls_exosome diverts a share of Golgi WLS:WNT3A into an
endosomal pool and packages it into the shared MVB cargo of l11_rab27b.
Notably, WNT3A is not one of the ligands the event lists. This change
takes the three the cell already builds -- WNT1 (l01_wnt1_export), WNT2
and WNT16 (l11_wnt16_wnt2_export) -- down the same two steps, reusing
that component rather than writing a second one. WNT10A and WNT11 have
no processing route here yet and are left out rather than invented.

What limits the step. The R-SNARE. PMID 22983114 (Gross, Chaudhary,
Bartscherer and Boutros, Nat Cell Biol 2012;14:1036-45; Drosophila wing
discs and human cells) shows Wnts are secreted on exosomes and carried on
their surface to induce signalling in target cells, and that "together
with the cargo receptor Evi/Wls, Wnts are transported through endosomal
compartments onto exosomes, a process that requires the R-SNARE Ykt6".
PMID 19837038 (Korkut et al., Cell 2009;139:393-404) is the companion
in vivo result for vesicular Evi/Wntless release across a synapse. So
inclusion into intraluminal vesicles is gated here on the doubly
prenylated YKT6 pool of l11_ykt6 -- the form that has both its farnesyl
and geranylgeranyl anchors and can engage a membrane -- read as a
retained factor. That same pool is spent on Golgi STX5:GOSR1:BET1L
assembly, so every ligand sent to exosomes is competing with COG-mediated
Golgi fusion for one lipidated R-SNARE, and the four ligands compete with
each other. This change adds the same gate to the WNT3A route in
l11_wls_exosome, which had ESCRT and SNARE supply assumed permissive.

Which source and destination see opposing changes, and what uses the
product. Each ligand's `golgi_wls_<wnt>` pool is the source, and it is
contested: its own processing step releases the ligand and returns WLS to
the ER for the next client, while this diversion sends the complex out
whole, so WLS on this route is not returned. More exosomal secretion
therefore means less secreted ligand on the conventional route and less
recycled WLS for the shared ER escort pool that every WNT draws on -- the
opposing change reaches the other ligands, not just this one. The
destination is the single `internal_secretory_mvb_cargo` pool, whose next
use is already built: RAB27B-GTP delivers it to the peripheral,
VAMP5-ready pool of l08_vamp5 for fusion and extracellular release. The
comparison this supports is secreted WNT1, WNT2 and WNT16 against
exosomal cargo and Golgi SNARE sets, at matched ER pulses, as YKT6 and
pit-associated DAB2 vary.

Quantities. Measured: none of the rates. PMID 22983114 is a genetic and
imaging study with no kinetics, and the exosome-borne fraction it
measures is not transferred. The packet's primary human hepatocyte total
of 8.14e+03 WLS copies per cell (PMID 35579278 EV2 Tab3 row 6264) is
whole-cell, with no compartment, active fraction or copies-to-U mapping,
and WLS abundance already has an owner in l03_porcn, so nothing is set
from it here. Borrowed: the 0.05/(U T) diversion and 0.5/T inclusion of
l11_wls_exosome, unchanged, so the four ligands enter the route on equal
terms, and its 0.5 U YKT6 half-response. Assumed: that WNT1, WNT2 and
WNT16 use this route as WNT3A does. PMID 22983114 demonstrates it for
Wnt3a in human cells and for Wg in Drosophila; the event's own ligand
list is the basis for extending it, and the shared WLS cargo receptor is
the reason the extension is plausible rather than a measured result for
each ligand. Limiting cases: exosome biogenesis itself is not modeled
beyond the gate -- no ESCRT subunit, tetraspanin or CD63 is resolved, and
the intraluminal vesicle is counted as one release equivalent per
complex; and the ligands leave on the exosome surface, as PMID 22983114
reports, so no further lipid or ectodomain change is applied. Implemented
without execution on an illustrative U,T scale; silent until a WNT pulse
and YKT6 are both supplied.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_wnt16_wnt2_export as pair
from runs.contributions.l01_wnt1_export import arrived as wnt1_golgi
from runs.contributions.l11_dab2 import pit
from runs.contributions.l11_rab27b import internal
from runs.contributions.l11_wls_exosome import WlsExosomeSorting
from runs.contributions.l11_ykt6 import double as ykt6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OtherWntExosomeSorting(WlsExosomeSorting):
    source = (
        "R-HSA-3781941 lists WNT1, WNT2 and WNT16 among the ligands "
        "secreted on exosomes with WLS. PMID 22983114 demonstrates the "
        "route for Wnt3a in human cells and Wg in Drosophila and shows "
        "it requires the R-SNARE Ykt6; PMID 19837038 shows vesicular "
        "Evi/Wntless release in vivo. Reuse the WNT3A diversion and "
        "inclusion rates of l11_wls_exosome without change, so no "
        "ligand is given a preference the evidence does not support, "
        "and keep the same doubly prenylated YKT6 gate. Each diverted "
        "complex leaves whole, so its WLS is not returned to the ER "
        "escort pool. Per-ligand differences in exosome loading are "
        "unknown here rather than equal by measurement."
    )


# Each endosomal stock holds one WLS and one ligand, as in l11_wls_exosome.
_routes = (("wnt1", wnt1_golgi), ("wnt16", pair.golgi_wnt16), ("wnt2", pair.golgi_wnt2))
endosomal = {label: cell.stock(cytosol, "endosomal_wls_" + label, U) for label, _ in _routes}
parts: tuple[Component, ...] = tuple(
    OtherWntExosomeSorting(complex_=golgi, pits=pit, endosomal=endosomal[label], snare=ykt6,
                           cargo=internal).named("l11b_wls_" + label + "_exosome_sorting")
    for label, golgi in _routes
)
# Empty by default; filled only from the conditional ER pulses of each ligand.
start: dict[Stock, Quantity] = {s: 0 * U for s in endosomal.values()}
