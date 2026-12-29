"""Q9BVS5 GO:0016433 and GO:0160107. PMID 23097428 reconstitutes
A58 methylation on human mt-tRNA Leu(UUR). PMID 27631568 identifies
16S m1A947. Supply an optional additional 16S cohort that enters
MTERF4 maturation after marking. This ordering is hypothetical and
does not impose obligatory marking on existing immature subunits.

R-HSA-6787508 TRMT61B tetramer, with R-HSA-6787525. Reactome curates
a homotetramer from PMID 23097428 and the bacterial TrmI fold. Every
methylation below needs the assembled enzyme, so the competent unit
is now built from four imported chains instead of being supplied
whole. Chain supply then limits tRNA Leu(UUR) m1A58, 16S m1A947 and
the mRNA sites together, and more steeply than in proportion.
No free-chain activity is assumed. Implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_mrps10 import material, small
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l06_mterf4 import immature
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CompetitiveMethylation(Component):
    source = (
        "Assume equal RNA affinities and rapid competitive occupancy. "
        "Use unit half saturation for each RNA alone and SAM. Choose "
        "one turnover per T at saturation to match the MTERF4 time "
        "scale. Matrix SAM allocation is owned by l06_trmt11."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    co1: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    co2_marked: Stock = reads_amount(U)
    nd4l: Stock = reads_amount(U)
    nd4l_marked: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    nd1: Stock = reads_amount(U)
    nd1_marked: Stock = reads_amount(U)
    cyb: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # R-HSA-9937518. Count sites A333, A458 and A707 as exchangeable.
    # One donor per unoccupied site, no prescribed order or cooperativity.
    _sites = 2 * cyb + single + nd1 + trna + rrna + co1 + co2 + nd4l + 3 * zero + 2 * one + two
    _per_site = turnover * enzyme * donor / (1 * U + donor) / (1 * U + _sites)
    # R-HSA-9937512, polyadenylated MT-ND1 A371.
    mark_nd1 = cycle(
        rate=_per_site * nd1,
        per_cycle=[spend(1, nd1), spend(1, donor), form(1, nd1_marked), form(1, product)],
        publish_extent=True,
    )
    # R-HSA-9937529, MT-CYB A616 and A617. Pool either singly marked
    # form and assume equal access to the remaining adjacent site.
    cyb_first = cycle(
        rate=_per_site * 2 * cyb,
        per_cycle=[spend(1, cyb), spend(1, donor), form(1, single), form(1, product)],
        publish_extent=True,
    )
    cyb_second = cycle(
        rate=_per_site * single,
        per_cycle=[spend(1, single), spend(1, donor), form(1, double), form(1, product)],
        publish_extent=True,
    )
    mark_leu = cycle(
        rate=_per_site * trna,
        per_cycle=[spend(1, trna), spend(1, donor), form(1, marked), form(1, product)],
        publish_extent=True,
    )
    mark_lsu = cycle(
        rate=_per_site * rrna,
        per_cycle=[spend(1, rrna), spend(1, donor), form(1, particle), form(1, product)],
        publish_extent=True,
    )

    # Reactome R-HSA-9937508, human matrix poly(A)-MT-CO1 A1472.
    mark_co1 = cycle(
        rate=_per_site * co1,
        per_cycle=[spend(1, co1), spend(1, donor), form(1, modified), form(1, product)],
        publish_extent=True,
    )

    # Reactome R-HSA-9937521, polyadenylated human MT-CO2.
    mark_co2 = cycle(
        rate=_per_site * co2,
        per_cycle=[spend(1, co2), spend(1, donor), form(1, co2_marked), form(1, product)],
        publish_extent=True,
    )

    # R-HSA-9937535. Count ND4L on its polyadenylated bicistronic
    # message. Leave downstream ND4 initiation unspecified.
    mark_nd4l = cycle(
        rate=_per_site * nd4l,
        per_cycle=[spend(1, nd4l), spend(1, donor), form(1, nd4l_marked), form(1, product)],
        publish_extent=True,
    )

    first = cycle(rate=_per_site * 3 * zero,
                  per_cycle=[spend(1, zero), spend(1, donor), form(1, one), form(1, product)],
                  publish_extent=True)
    second = cycle(rate=_per_site * 2 * one,
                   per_cycle=[spend(1, one), spend(1, donor), form(1, two), form(1, product)],
                   publish_extent=True)
    third = cycle(rate=_per_site * two,
                  per_cycle=[spend(1, two), spend(1, donor), form(1, three), form(1, product)],
                  publish_extent=True)


class SupportedOutput(Component):
    """CO1 output, which a ribosome-associated factor stimulates."""

    source = (
        "GP-Q69YU5-0033617. PMID 34969438 (Dennerlein and colleagues "
        "2021, eLife, abstract read; ribosomes and associated proteins "
        "purified from human mitochondria) identifies TMEM223 as a "
        "ribosome-associated protein of complex IV biogenesis that "
        "stimulates the translation of COX1 mRNA and is a constituent "
        "of early COX1 assembly intermediates. Before this nothing "
        "stimulated CO1 output, so complex IV biogenesis could not "
        "respond to this factor. Keep the TemplateOutput law below and "
        "multiply it by the same basal-plus-saturable form that "
        "l03_mtnd2 uses for MITRAC15 on ND2: assumed 0.6 basal, so a "
        "factor-free ribosome still makes 60% of the reference, "
        "doubling at saturation with a 1 U midpoint, normalized to 1 at "
        "the 1 U resting factor pool. The abstract gives the direction "
        "and the ribosome association, no magnitude, and the early "
        "assembly intermediate that holds TMEM223 is not resolved here."
    )
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    relative = parameter(0.5, nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    basal = parameter(0.6, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    _support = basal + (1 - basal) * 2 * factor / (half + factor)
    translate = cycle(
        rate=activity * _support * ssu * lsu * (unmarked + relative * modified) * precursor,
        per_cycle=[spend(1, precursor), form(1, product)], publish_extent=True,
    )


class TemplateOutput(Component):
    source = (
        "Li et al., Mol Cell 68, 993-1005 (2017), human mitochondrial "
        "coding-region m1A and translational repression. Assume half "
        "completion efficiency at each single site, not a measured effect. "
        "Borrow MRPS10 output per material unit with 1 U of each subunit "
        "and template. Assume rapid subunit reuse, insertion and buffered "
        "energy. The extra template cohort shares finite peptide material "
        "with generic translation, capped at two pool equivalents per T."
    )
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    relative = parameter(0.5, nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    translate = cycle(
        rate=activity * ssu * lsu * (unmarked + relative * modified) * precursor,
        per_cycle=[spend(1, precursor), form(1, product)], publish_extent=True,
    )


active, trna, marked, rrna, co1, modified, protein = (
    cell.stock(matrix, name, U) for name in
    ("active_trmt61b", "mt_leu_uur_unmarked", "mt_leu_uur_m1a58", "lsu_before_m1a947",
     "poly_a_mt_co1", "poly_a_mt_co1_m1a1472", "new_mt_co1_subunit")
)


class Co3Output(Component):
    source = (
        "R-HSA-9937518. Borrow TemplateOutput kinetics. Assume independent "
        "completion penalties per marked site, with no measured site ranking."
    )
    zero: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    relative = parameter(0.5, within=(0, 1))
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    _effective = zero + relative * (one + relative * (two + relative * three))
    translate = cycle(
        rate=activity * ssu * lsu * _effective * precursor,
        per_cycle=[spend(1, precursor), form(1, product)], publish_extent=True,
    )


class CybOutput(Component):
    source = (
        "Reactome R-HSA-9937510 double mark. Assume the same completion "
        "penalty at either site as for CO3. Joint occupancy is unknown."
    )
    cyb: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    relative = parameter(0.5, within=(0, 1))
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    _effective = cyb + relative * (single + relative * double)
    translate = cycle(
        rate=activity * ssu * lsu * _effective * precursor,
        per_cycle=[spend(1, precursor), form(1, product)], publish_extent=True,
    )


class MaterialAccess(Component):
    source = "Share the finite MRPS10 peptide budget across all template outputs."
    precursor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)


class Tetramerization(Component):
    source = (
        "Assumed. Four chains per tetramer in one lumped step, second "
        "order in free chain at 1/(U T), a rate-limiting encounter "
        "followed by fast closure, as for the AFG3L2 ring. No "
        "dissociation of a closed tetramer. Intermediates unresolved."
    )
    chain: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=joining * chain * chain,
                  per_cycle=[spend(4, chain), form(1, tetramer)], publish_extent=True)


# Rest point, arithmetic in U and T. Tetramer loss 0.05/T at 1 U needs
# 0.05 U/T of tetramers, so free chain rests at its square root,
# 0.223607 U. Supply is four per tetramer plus the free loss:
# 0.2 + 0.0111803 = 0.2111803 U/T. Replaces the direct supply of
# competent oligomer. Absorbs translation, import and processing.
# No Translation makes TRMT61B.
chain = cell.stock(matrix, "free_trmt61b_chain", U)
co2 = cell.stock(matrix, "poly_a_mt_co2", U)
co2_marked = cell.stock(matrix, "poly_a_mt_co2_m1a185", U)
protein2 = cell.stock(matrix, "new_mt_co2_subunit", U)
nd4l = cell.stock(matrix, "poly_a_mt_nd4l_nd4", U)
nd4l_marked = cell.stock(matrix, "poly_a_mt_nd4l_nd4_m1a252", U)
protein3 = cell.stock(matrix, "new_mt_nd4l_subunit", U)
co3 = tuple(cell.stock(matrix, f"poly_a_mt_co3_m1a_{n}", U) for n in range(4))
protein4 = cell.stock(matrix, "new_mt_co3_subunit", U)
forms = dict(zip(("zero", "one", "two", "three"), co3))
nd1 = cell.stock(matrix, "poly_a_mt_nd1", U)
nd1_marked = cell.stock(matrix, "poly_a_mt_nd1_m1a371", U)
nd1_protein = cell.stock(matrix, "new_mt_nd1_subunit", U)
cyb = tuple(cell.stock(matrix, f"poly_a_mt_cyb_m1a_{n}", U) for n in range(3))
cyb_protein = cell.stock(matrix, "new_mt_cyb_subunit", U)
writer = CompetitiveMethylation(
    nd1=nd1, nd1_marked=nd1_marked,
    cyb=cyb[0], single=cyb[1], double=cyb[2],
    enzyme=active, donor=sam, product=sah, trna=trna, marked=marked,
    rrna=rrna, particle=immature, nd4l=nd4l, nd4l_marked=nd4l_marked,
    **forms, co2=co2, co2_marked=co2_marked, co1=co1, modified=modified,
)
tmem223 = cell.stock(matrix, "ribosome_associated_tmem223", U)
output = SupportedOutput(ssu=small, lsu=mature_large, unmarked=co1, modified=modified,
                         precursor=material, product=protein,
                         factor=tmem223).named("translate_mt_co1")
output2 = TemplateOutput(ssu=small, lsu=mature_large, unmarked=co2, modified=co2_marked,
                    precursor=material, product=protein2).named("translate_mt_co2")
output3 = TemplateOutput(ssu=small, lsu=mature_large, unmarked=nd4l, modified=nd4l_marked,
                         precursor=material, product=protein3).named("translate_mt_nd4l")
output4 = Co3Output(ssu=small, lsu=mature_large, precursor=material, product=protein4, **forms)
nd1_output = TemplateOutput(
    ssu=small, lsu=mature_large, unmarked=nd1, modified=nd1_marked,
    precursor=material, product=nd1_protein,
).named("translate_mt_nd1")
cyb_output = CybOutput(
    ssu=small, lsu=mature_large, cyb=cyb[0], single=cyb[1], double=cyb[2],
    precursor=material, product=cyb_protein,
)
parts: tuple[Component, ...] = (
    synthesis(tmem223, 0.05 * U / T, source="Assume balanced delivery of 1 U ribosome-associated factor."),
    degradation(tmem223, 0.05 / T, source="Borrow the 20 T lifetime of other matrix assembly factors. No TMEM223 row in the hepatocyte tables."),
    cyb_output, nd1_output,
    writer, output, output2, output3, output4, MaterialAccess(precursor=material),
    Tetramerization(chain=chain, tetramer=active).named("l03b_trmt61b_tetramer_assembly"),
    Access(pool=chain).named("l03b_free_trmt61b_chain_access"),
    # Methylation here and ribosome priming in l03_co1_arrest.
    Access(pool=co1).named("poly_a_mt_co1_access"),
    synthesis(chain, 0.2111803 * U / T, source="Balance 1 U tetramers and free chain loss."),
    degradation(chain, 0.05 / T, source="Assumed 20 T mean life of an unassembled chain."),
    degradation(active, 0.05 / T, source="Borrow METTL8 mean life of 20 T."),
)
# Template sum stays fixed. The methylation extents sum to SAH made here.
start: dict[Stock, Quantity] = {
    chain: 0.223607 * U,
    nd1: 0 * U, nd1_marked: 0 * U, nd1_protein: 0 * U,
    **{x: 0 * U for x in cyb}, cyb_protein: 0 * U,
    active: 1 * U, trna: 0 * U, marked: 0 * U, rrna: 0 * U,
    co1: 0 * U, modified: 0 * U, protein: 0 * U, tmem223: 1 * U,
    co2: 0 * U, co2_marked: 0 * U, protein2: 0 * U,
    nd4l: 0 * U, nd4l_marked: 0 * U, protein3: 0 * U,
    **{x: 0 * U for x in co3}, protein4: 0 * U,
}
