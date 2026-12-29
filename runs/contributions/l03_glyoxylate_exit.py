"""RE-6784436. Matrix glyoxylate reaches the cytosol.

Reactome R-HSA-6784436: an unknown carrier transports mitochondrial
glyoxylate to the cytosol. The event names no protein, so neither does
this module.

l03_hoga1 splits 4-hydroxy-2-oxoglutarate into pyruvate and matrix
glyoxylate on the hydroxyproline route, and l03_agxt2_gly lets matrix
AGXT2 transaminate glyoxylate to glycine, but the matrix pool had no
exit. l10_grhpr reduces cytosolic glyoxylate to glycolate with NADPH
and holds a peroxisomal pore for the same acid that is switched off by
default, so the cytosolic pool had no mitochondrial source.

Here the acid crosses in both directions. Another component sees
hydroxyproline carbon reach the cytosol: GRHPR now has a source for
the glyoxylate it detoxifies, which spends cytosolic NADPH that the
pentose phosphate route supplies, and the matrix pool is drawn down so
AGXT2 makes less glycine from it and keeps more of its PMP for alanine
and BAIBA. The peroxisomal pore of l10_grhpr stays off and is a
separate route.

Limits. With no carrier named there is no protein, no
counter-substrate and no drive debited, and the rate is assumed. The
same first-order permeability is used in both directions, so the two
pools equalize rather than being driven apart. Matrix glyoxylate
starts empty in l03_hoga1, so the default cell is unchanged until
hydroxyproline carbon is supplied. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_hoga1 import glyoxylate as inside
from runs.contributions.l10_grhpr import acid as outside


class GlyoxylateExit(Component):
    source = (
        "R-HSA-6784436 for the direction and the destination; the event "
        "names no carrier and gives no rate. Assume 0.25/T each way, "
        "the l08_pxmp2_ketone small-acid scale that l10_grhpr borrows "
        "for its own pore, with equal effective volumes."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.25 / T, nonnegative=True)
    leave = flow(source=inside, target=outside, rate=permeability * inside, publish_total=True)
    enter = flow(source=outside, target=inside, rate=permeability * outside, publish_total=True)


parts: tuple[Component, ...] = (
    GlyoxylateExit(inside=inside, outside=outside).named("l03_glyoxylate_matrix_exit"),
)
# Matrix glyoxylate keeps its policy in l03_agxt2_gly and the cytosolic
# acid its own in l10_grhpr. Illustrative: supply 4-hydroxy-2-oxoglutarate
# and compare glycolate with the glycine AGXT2 makes.
start: dict[Stock, Quantity] = {}
