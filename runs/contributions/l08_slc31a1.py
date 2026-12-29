"""Give the cytosolic Cu(I) pool an import route: SLC31A1 (CTR1) carries
copper in from outside, and ATOX1 immediately has something to carry.

R-HSA-437300 (Reactome human release 99, Metal ion SLC transporters):
SLC31A1 transports Cu1+ from the extracellular region to the cytosol,
catalyst group SLC31A1 O15431, referencing PMID 9207117 and PMID 11734551
among others.

What the cell had, and what opposing change this makes. l02_atox owns
`buffered_cu_i`, the buffered cytosolic Cu(I) equivalents, and spends them:
apo-ATOX1 captures one, the loaded chaperone hands it across ATP7B for one
ATP, and the delivered copper is counted. l07_dbh reads the loaded
chaperone as well, and l11_sumf1 and l05_sumf2 hold copper-loaded SUMF1.
But `buffered_cu_i` starts at zero and nothing fills it: the chaperone has
no source, so the whole copper branch sits still. This is that source. The
extracellular pool declared here falls as the cytosolic pool rises, one for
one, and the rise is what ATOX1, ATP7B's ATP debit and the delivered-copper
count downstream of it all see change. Nothing else fills `buffered_cu_i`,
so the import rate sets the branch outright, which also means the external
amount below is the knob for every comparison on it.

The molecular form, and what is not claimed. PMID 11734551 (Lee, Pena,
Nose & Thiele, J Biol Chem 2002;277:4380-7, human CTR1 in cultured cells)
characterises the transport as metal-specific for Cu(I), saturable and
high-affinity, with an apparent Km in the low micromolar range, and not
driven by ATP hydrolysis or by the sodium gradient. PMID 9207117 (Zhou &
Gitschier, Proc Natl Acad Sci 1997;94:7481-6) identified hCTR1 by rescue of
a yeast copper-uptake mutant, which fixes the direction and the substrate
but no rate. So this is written as a saturable, unenergised carrier cycle:
no ATP is spent, no ion is co-moved, and no membrane potential term is
used, which is the honest reading of an uptake step whose driving force is
the gradient plus cytosolic buffering rather than a coupled ion. Cu(I) is
the substrate: outside the cell copper is largely Cu(II) and a surface
metalloreductase has to reduce it first, a step this cell does not have, so
the external pool here is already-reduced copper and the effective rate
absorbs that reduction. Reactome's catalyst is the SLC31A1 group and the
transporter is reported to work as an oligomeric channel; the carrier pool
counts functional transport units, not subunits, since the event gives no
subunit stoichiometry and no assembly step is resolved here.

Quantities. Measured: Cu(I) specificity, saturability and
energy-independence (PMID 11734551), and SLC31A1 abundance, 8.49e4 copies per
cell in primary human hepatocytes (Niu et al., PMID 35579278, EV2 Tab3 row
2243, estimated median of 3, whole-cell). That abundance is whole-cell and
not surface-resolved -- CTR1 cycles between the plasma membrane and
endosomes, so only a fraction is carrying at any time -- so it is recorded
and not converted: the 1 U carrier below is the illustrative unit this cell
uses for a single transporter cohort, and 1 U stands for that unresolved
surface fraction rather than for 8.49e4 copies. Borrowed: the 1 mM per
external U bath mapping of l08_smit2, applied to the published low
micromolar Km to give the 0.005 U half-saturation, which carries that
paper's affinity onto this cell's scale on the same terms as the inositol
transporters; and the 1/T saturated turnover and the 20 T carrier residence
those transport modules assume. Assumed: the external supply, held constant
over the episode as a bath rather than depleted to zero, and that all of the
carrier pool is competent and apically available. The effective turnover
absorbs the reductase step, the endosomal recycling of CTR1, and the
cytosolic glutathione and metallothionein buffering that keeps free copper
far below one atom per cell; it does not represent aqueous free copper, the
same caution l02_atox states for its pool. Implemented without execution on
the illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_atox import donor as cytosolic
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CopperUptake(Component):
    source = (
        "PMID 11734551: human CTR1 transport of Cu(I) is metal-specific, "
        "saturable and high-affinity, with an apparent Km in the low "
        "micromolar range, and is not driven by ATP or by the sodium "
        "gradient; PMID 9207117 fixes the direction by yeast rescue. One "
        "copper in per cycle, carrier retained, nothing co-transported "
        "and no nucleotide spent. Borrow the 1 mM per external U mapping "
        "of l08_smit2 for the half-saturation, so this and the inositol "
        "carriers read external concentrations on one scale, and borrow "
        "its 1/T saturated turnover at unit carrier. The denominator "
        "cannot vanish. The rate absorbs the surface metalloreductase "
        "that makes Cu(I), CTR1's endosomal recycling and the fraction "
        "of the measured whole-cell abundance actually at the surface."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.005 * U, nonnegative=True)
    import_ = cycle(rate=turnover * carrier * bath / (bath + half),
                    per_cycle=[move(1, bath, delivered)], publish_extent=True)


# Reduced external copper and the surface carrier cohort. The cytosolic
# destination is l02_atox's `buffered_cu_i`, which that module owns and
# spends; this only fills it.
bath = cell.stock(cytosol, "outside_cu_i", U)
carrier = cell.stock(cytosol, "surface_slc31a1", U)
parts: tuple[Component, ...] = (
    Access(pool=bath).named("l08_slc31a1_bath_access"),
    CopperUptake(carrier=carrier, bath=bath,
                 delivered=cytosolic).named("l08_slc31a1_copper_uptake"),
    synthesis(carrier, 0.05 * U / T, source=(
        "Assume production balancing the 1 U surface cohort, the convention "
        "this cell's transport modules use. Absorbs SLC31A1 transcription, "
        "translation and the endosome-to-surface recycling that actually "
        "sets how much carrier is exposed; the measured 8.49e4 copies per "
        "cell (PMID 35579278) is whole-cell and does not fix it.")),
    degradation(carrier, 0.05 / T, source=(
        "Borrow the 20 T surface residence the other carriers here assume. "
        "Copper-stimulated degradation of CTR1 is reported but not rated, "
        "and is not made copper-dependent.")),
)
start: dict[Stock, Quantity] = {bath: 1 * U, carrier: 1 * U}
