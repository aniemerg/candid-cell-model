"""HAS2, the missing third synthase, and the AMPK state that turns it
down (R-HSA-2160851, Reactome human release 99, "HAS1,2,3 mediate the
polymerization and export of HA").

What the cell had. The event names three synthases and the cell has two:
l01_has1 builds the surface HAS1 cohort, draws one UDP-GlcNAc and one
UDP-glucuronate per repeat, releases two UDP and extrudes the
disaccharide into the pericellular pool; l08_has3 adds HAS3 with its
own donor midpoints and a two-stage extrusion. HAS2, the isoform the
1996 cloning work separated from the other two (PMID 8798477,
PMID 8798544, this event's two original references), was absent.

Which source and destination move oppositely, and what uses the
product. Every repeat takes one UDP-GlcNAc from the shared ER-facing
donor pool that l02_glycan owns and all N-glycosylation draws on, and
one UDP-glucuronate from the pool l01_has1 declares, and puts one
disaccharide into the pericellular chain pool outside: the two donor
pools fall as the polymer grows. The recycled carrier is the
nucleotide: two UDP come back to the cytosolic pool per repeat, for
recharge by the same machinery every other glycosyltransferase
depends on, so hyaluronan synthesis is a drain on donors and a source
of UDP at once. Downstream of the product, the pericellular repeats
are the pool STAB2 clears, CD44 reads in l04_cd44_v10, and GUSB and
the hyaluronidase route degrade in l10b_gusb_hyaluronan. Adding a third
synthase to the same product pool therefore changes what all of those
see, and it competes with HAS1 and HAS3 for both donors.

Reuse rather than a third copy. This instantiates l01_has1's own
HyaluronanExtension component on a HAS2 cohort: same stoichiometry,
same two donors, same UDP return, same pericellular product. A new
class would have been a parallel copy of a mechanism already written
twice.

The conditional: the energy state. Human primary orbital fibroblasts
treated with PDGF-beta show suppressed AMPK phosphorylation and a
large hyaluronan response, and restoring AMPK phosphorylation with
metformin or the direct activator AICAR reduces hyaluronan
accumulation 2.3- to 3.1-fold (PMID 41871797). So the synthase pool is
scaled down by the active AMPK of l03_prkaa2_acc2, the same kinase
cohort that phosphorylates ACC2 there, with a saturating form and the
cell's standard 1 U half response. Measured: that AMPK activity
suppresses hyaluronan accumulation in human cells, and the 2.3-3.1-fold
size of it, which sets the suppression at 0.6 -- a 2.5-fold reduction
at saturation, within the reported range. Assumed: that the effect acts
on the synthase rather than on donor supply or on degradation. The
measurement is of accumulated hyaluronan in one fibroblast type, not a
synthase rate, and the molecular target on HAS2 is not identified here;
a phosphorylated HAS2 state is deliberately not declared, because
without that identification it would assert a residue this module
cannot cite. The suppression is therefore an effective scaling of the
active cohort, replaceable by an explicit phospho-state once the site
is carried.

Other values. The activity coefficient is l01_has1's 1/(U**2 T),
unchanged: PMID 23303191, cited in l08_has3, ranks the isoforms by how
well they hold up under limited UDP-GlcNAc -- HAS3 better than HAS1 --
without giving HAS2 a constant, so placing HAS2 at the HAS1 scale is a
choice between the two bounds and is assumed. The supply and loss are
l01_has1's 0.1 U/T and 0.1/T, also assumed, and the cohort starts at
zero rather than at HAS1's 1 U so the existing two-isoform comparison
is unchanged until HAS2 is supplied: raise its start or its supply to
run the three-isoform case. Chain length is not resolved, as in both
existing modules, so one U of repeats is a disaccharide count and
carries no molecular-mass claim -- which matters here, since the
high-mass product is what distinguishes HAS2 in the literature and is
exactly what this representation cannot express.

Ownership: l01_has1 owns the component, the UDP-glucuronate pool and
the pericellular product; l02_glycan owns the amino sugar donor and the
UDP pool; l03_prkaa2_acc2 owns the kinase. This module owns the HAS2
cohort, its supply, its loss and the suppression.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow,
)
from runs.contributions.l01_has1 import HyaluronanExtension, repeats, uronate
from runs.contributions.l02_glycan import donor, udp
from runs.contributions.l03_prkaa2_acc2 import active as ampk
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Has2Extension(HyaluronanExtension):
    source = (
        "PMID 8798477 and PMID 8798544 separate HAS2 from the other two "
        "human synthases; PMID 23303191 (cited in l08_has3) ranks donor "
        "tolerance as HAS3 above HAS1 without a constant for HAS2. Keep "
        "every l01_has1 coefficient, so HAS2 sits at the HAS1 scale "
        "between the two reported bounds -- assumed, not measured. One "
        "UDP-GlcNAc and one UDP-glucuronate per repeat, two UDP "
        "returned, chain length unresolved."
    )


class EnergySuppression(Component):
    """Active AMPK scales down the effective HAS2 delivery."""

    source = (
        "PMID 41871797, primary human orbital fibroblasts: PDGF-beta "
        "suppresses AMPK phosphorylation and drives hyaluronan, and "
        "restoring it with metformin or AICAR cuts hyaluronan "
        "accumulation 2.3- to 3.1-fold. Take 0.6 suppression at "
        "saturation, a 2.5-fold reduction inside that range, with the "
        "cell's 1 U half response. The kinase is read, not consumed. "
        "No HAS2 phospho-site is asserted: the measurement is of "
        "accumulated polymer, not of a synthase rate."
    )
    kinase: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    half = parameter(1 * U, within=(0.001, 1000))
    suppression = parameter(0.6, within=(0, 1))
    reduce = control(target=supply,
                     replace=supply.baseline * (1 - suppression * kinase / (half + kinase)))


has2 = cell.stock(cytosol, "surface_active_has2", U)
supply = synthesis(has2, 0.1 * U / T,
                   source="Borrow the l01_has1 membrane delivery balancing loss at 1 U. "
                          "Scaled by the AMPK term below; assumed, not measured.")
parts: tuple[Component, ...] = (
    Has2Extension(enzyme=has2, amino_sugar=donor, uronate=uronate, udp=udp,
                  repeats=repeats).named("l08_has2_extension"),
    EnergySuppression(kinase=ampk, supply=supply.produce).named("l08_has2_energy_suppression"),
    supply,
    degradation(has2, 0.1 / T, source="Borrow the l01_has1 effective 10 T surface lifetime."),
    Access(pool=has2).named("l08_surface_active_has2_access"),
)
# Illustrative: start the HAS2 cohort at zero and raise it against the
# standing HAS1 and HAS3 pulse, comparing pericellular repeats, both
# donor pools and the cytosolic UDP return, then raise active AMPK to
# see the suppression. Count each UDP-GlcNAc once across the donor pool,
# the repeat it became and the UDP released, and each synthase chain once
# across its cohort and its loss.
start: dict[Stock, Quantity] = {has2: 0 * U}
