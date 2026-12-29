"""R-HSA-2685505. Two-pore channels let lysosomal calcium into the cytosol.

PMID 19620632 (Calcraft et al. 2009, abstract read): human TPC1 and TPC2
are endolysosomal, NAADP-evoked calcium signals grow with TPC1
overexpression and shrink after knockdown, and one conserved pore residue
is needed for release. PMID 19387438 (Zong et al. 2009, abstract read):
responses to NAADP disappear when the lysosomal proton gradient is
dissipated or TPC2 is removed, and are only reduced by emptying ER stores
or blocking InsP3 receptors, so the acidic store is the primary source and
the ER amplifies.

The cell had no lysosomal calcium at all. l09_mcoln3 releases from a
separate endosomal aliquot, gated by PI(3,5)P2, into the same shared
cytosolic pool; the acidic lysosomal store and its NAADP channel were
missing. Here a lysosomal calcium aliquot and an assembled TPC1 and TPC2
cohort are declared, and NAADP opens them.

Opposing changes: the lysosomal aliquot falls and the shared exchangeable
calcium of l01_cardiac rises. What uses the delivered cargo: everything
reading that pool, which is where the amplification the second paper
describes actually happens in this cell. SERCA (l10_serca), which owns its
policy, pumps it into the SR; the mitochondrial uniporter route, calpain,
calmodulin-dependent enzymes such as ADCY1 and PDE1C, the TRPV channels
and the transglutaminases all draw on it. The channel is a carrier that is
not consumed and is reused at once.

Gating and what stays out. Release is gated on NAADP, which is declared
here with no synthase in the cell, so it is an optional messenger and zero
by default. The proton gradient the second paper shows to be required is
read from the lysosomal proton pool of l08_zinc, which the V-ATPase fills,
so losing acidification closes this route; no proton is moved, since the
counterion is unresolved. PI(3,5)P2 activation of these channels and the
mTORC1 brake on TPC2 are both outside what these two papers show and are
unknown here, not zero. Refilling of the lysosomal store is not resolved
either, so the aliquot only empties.

The channel, the messenger and the aliquot all start at zero, so the
default cell is unchanged. Supply the aliquot with a messenger pulse and
compare cytosolic calcium, SERCA loading and calpain cleavage against the
MCOLN3 route. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_zinc import acid, lysosome
from runs.nuclear_inventory import cell
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation, synthesis


class AcidicStoreRelease(Component):
    source = (
        "PMID 19620632 and 19387438 for the channel, the source and the "
        "proton-gradient requirement; neither reports a conductance or an "
        "NAADP affinity that is converted here. Borrow the l09_mcoln3 "
        "release law unchanged: 1/(U T) permeability at unit channels and a "
        "0.5 U half activation, now on NAADP in place of PI(3,5)P2, and a "
        "1 U half response on lumenal protons for the gradient requirement. "
        "Assume an inward-rectifying drive with no counterion and no "
        "voltage or pH dependence beyond that. TPC1 and TPC2 are pooled as "
        "one cohort, which the papers distinguish by subcellular position."
    )
    channel: Stock = reads_amount(U)
    messenger: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    acid_half = parameter(1 * U, within=(0.001, 1000))
    release = flow(source=lumen, target=cyt,
                   rate=(permeability * channel * lumen * messenger / (half + messenger)
                         * protons / (acid_half + protons)),
                   publish_total=True)


channel = cell.stock(lysosome, "active_tpcn1_tpcn2", U)
lumen = cell.stock(lysosome, "calcium", U)
messenger = cell.stock(cytosol, "naadp", U)
# Cytosolic calcium keeps its allocation in l10_serca and the lumenal
# protons theirs in l08_zinc. Both are read here, and only calcium moves.
parts: tuple[Component, ...] = (
    AcidicStoreRelease(channel=channel, messenger=messenger, protons=acid, lumen=lumen,
                       cyt=calcium).named("l09_tpcn_acidic_store_release"),
    synthesis(channel, 0 * U / T, source="Optional assembled endolysosomal channel cohort."),
    degradation(channel, 0.1 / T, source="Borrow the 10 T MCOLN3 channel residence."),
    synthesis(messenger, 0 * U / T, source="Optional messenger pulse; no NAADP synthase is in this cell."),
    degradation(messenger, 0.1 / T,
                source="Assume a 10 T messenger lifetime, matching the channel scale. Not measured."),
)
start: dict[Stock, Quantity] = {channel: 0 * U, lumen: 0 * U, messenger: 0 * U}
