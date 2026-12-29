"""R-HSA-8853391. Cytosolic Man5GlcNAc crosses into the lysosome.

PMID 9008702 (Saint-Pol et al. 1997, HepG2 cells permeabilized with
streptolysin O after a mannose pulse-chase, abstract read, the paper
l02_man2c1 cites as PMC2132453): total cellular free oligosaccharides are
lost with a half-life of 3 to 4 hours, the V-ATPase inhibitor concanamycin
A stabilizes them and lets the authors see partially trimmed glycans move
from the cytosol into a membrane-bound compartment, inhibitors of autophagy
do not affect that movement, and Percoll gradients put the degradation of
the cytosol-made linear Man5GlcNAc in a compartment that sediments with
lysosomes. Two treatments block the movement: swainsonine, which makes the
cytosol accumulate large free glycans with eight or nine mannoses, and
agents that lower cellular ATP, which leave linear Man5GlcNAc in the
cytosol.

This closes the route l09_man2c1_man9 opened and left hanging. MAN2C1
trims the free high-mannose GlcNAc1 glycan of l02_engase to Man5GlcNAc in
the cytosol; the lysosome, meanwhile, had a free_man5glcnac pool in
l09_man2b1_outer with nothing feeding it, from which MAN2B1 removes two
outer mannoses, MAN2B2 and MAN2B1 take the core apart and the mannose
leaves through the export sites of l02_manba_export.

Opposing changes: cytosolic Man5GlcNAc falls, the lysosomal pool rises,
one glycan at a time, and the transporter is recycled immediately. What
uses the delivered cargo is that lysosomal mannosidase chain and, through
it, the lumenal mannose pool and its export, which returns mannose to the
cytosol where HK1 can trap it as mannose 6-phosphate.

What competes: the large free glycan of l02_engase, which is what
swainsonine makes accumulate, occupies the transporter in this model
without being carried, so an ENGASE pulse that outruns MAN2C1 slows its
own delivery.

The transporter, which the paper does not identify, and the ATP
requirement are both effective here. ATP gates the rate and is not
consumed, since nothing shows the carrier hydrolyses it rather than
depending on it indirectly, so that gate absorbs whatever couples the two.
The acidification result is about where the glycans are degraded, not
about a proton-coupled carrier, so no proton moves.

The transporter cohort is zero by default and the glycan needs an ENGASE
substrate pulse, so the default cell is unchanged. Supply the glycan and
compare lysosomal Man5GlcNAc, lumenal mannose and cytosolic Man6P with the
cohort present or absent. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_engase import gn1
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_man2b1_outer import five as lumen
from runs.contributions.l09_man2c1_man9 import trimmed
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycanImport(Component):
    source = (
        "R-HSA-8853391 and PMID 9008702 for the movement, its ATP "
        "dependence and the block by accumulated large glycans; no rate, "
        "carrier or affinity is reported. One effective transport site "
        "stands for the unidentified carrier, following the lysosomal "
        "mannose export sites of l02_manba_export. Borrow the 1/(U T) "
        "dilute scale and 1 U midpoint used across the lysosomal "
        "glycosidases here, with the large glycan competing at the same "
        "assumed affinity, which is how the swainsonine result is "
        "represented and is not a measured inhibition constant. The 3 to 4 "
        "hour half-life of cellular free glycans is not converted to T."
    )
    carrier: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    atp_half = parameter(1 * U, within=(0.001, 1000))
    deliver = flow(source=cytosolic, target=lumen,
                   rate=(turnover * carrier * cytosolic * half / (half + cytosolic + large)
                         * atp / (atp_half + atp)),
                   publish_total=True)


# The cytosolic glycan is declared in l09_man2c1_man9 and had no consumer,
# the lumenal pool in l09_man2b1_outer and ATP in l10_exchange with its own
# allocation. Only the transport sites are new.
carrier = cell.stock(lysosome, "effective_free_glycan_import_sites", U)
parts: tuple[Component, ...] = (
    GlycanImport(carrier=carrier, cytosolic=trimmed, large=gn1, atp=atp_c,
                 lumen=lumen).named("l09_man5_glcnac_import"),
    synthesis(carrier, 0 * U / T, source="Optional transport cohort; the carrier is unidentified."),
    degradation(carrier, 0.1 / T, source="Borrow the 10 T lysosomal mannosidase lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
