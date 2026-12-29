"""R-HSA-350158. Legumain opens the endocytosed carrier so the
25-hydroxyvitamin D inside it can be 1-alpha-hydroxylated, which is the
only reason the renal uptake route exists.

Reactome has LGMN hydrolyse GC, the vitamin D-binding protein, releasing
CUBN and 25(OH)D in the endolysosome, citing Nykjaer et al. 1999 (Cell
96:507-15, PMID 10052453). That work showed, in mice and in proximal
tubule, that 25(OH)D3 bound to its plasma carrier is filtered through
the glomerulus and reabsorbed by megalin, that endocytosis is required
both to preserve the steroid and to deliver the precursor for
1,25(OH)2D3 generation, and that megalin-null animals cannot retrieve it
and develop vitamin D deficiency and bone disease. So the release and
the activation that follows it are one story, and the second step is
what makes the first matter.

What was missing. l09_cubam_gc and l11_lrp2 capture filtered
GC:25(OH)D with Cubam and megalin, return both receptors, and deliver
the cargo to lysosomal_gc_calcidiol, where it stopped: nothing in the
cell opened the carrier. At the other end l05_vdr holds a nuclear
calcitriol pool that ligates VDR and pairs it with RXRB, and that
l10_vdr_sumo2 competes for, but nothing produced the ligand. This joins
the two ends. Cubilin is not released again here, because this cell's
route already returns it before lysosomal delivery, so only the carrier
protein and the steroid are accounted for.

The two steps. Legumain, an asparaginyl endopeptidase with an acidic
optimum, cuts the carrier: one delivered complex gives one free
25-hydroxyvitamin D and one carrier-peptide equivalent, which is where
this module's accounting of the protein stops. Then CYP27B1, the
mitochondrial 25-hydroxyvitamin D3 1-alpha-hydroxylase that Kitanaka et
al. 1998 (N Engl J Med 338:653-61, PMID 9486994) identified through
inactivating mutations in pseudovitamin D-deficiency rickets, puts the
1-alpha hydroxyl on it, giving the calcitriol l05_vdr needs.

What limits the steps, and what sees the change. The delivered complex,
which exists only as fast as Cubam and megalin clear it from the
filtrate, so the whole endocytic route now has a visible consequence
instead of filling a dead pool. The legumain cohort, carried here as an
effective supply and first-order loss because no maturation route for
prolegumain is in this cell. And for the hydroxylation, the same
mitochondrial electron and oxygen supply the CYP11A1 route of l03_star
draws on: reduced FDX1, matrix NADPH and matrix O2. A sterol side-chain
cleavage pulse and this hydroxylation therefore compete for the same
carrier and the same NADPH, and the FDXR chain of l06_fdxr sets how fast
either is served. Downstream, calcitriol ligates VDR, which pairs with
RXRB and which l10_vdr_sumo2 marks with SUMO, so vitamin D uptake now
reaches a transcription factor.

Counts. One carrier and one steroid per delivered complex. One NADPH to
NADP and one O2 per hydroxylation, with water and protons buffered, as
in l03_star. The carrier peptides are counted once and go no further.

What the fixed amounts absorb. The CYP27B1 cohort is held at a balanced
supply and loss, which stands in for the PTH, FGF23 and calcitriol
feedback that actually set this enzyme's abundance and that have no
owner in this cell; a run that varies that cohort is varying the whole
regulatory layer at once. The legumain supply absorbs transcription,
lysosomal delivery and the acidic autocatalytic maturation of
prolegumain. The hydroxylation step also absorbs the escape of the free
secosteroid from the lysosome and its entry into the mitochondrion,
which no transporter in this cell carries; as a lipophilic secosteroid
it is taken to reach the enzyme without a carrier, and the product is
likewise taken to reach the nucleus, which is where l05_vdr holds it.

Optional context. With filtered GC:25(OH)D and surface Cubam and
megalin, follow the lysosomal complex, free 25(OH)D, calcitriol, ligated
VDR and the VDR:RXRB pair, with legumain and then CYP27B1 switched off in
turn. Compare matrix NADPH left for the l03_star route. Implemented from
the equations and parse-checked only. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l03_star import fdx1
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l05_vdr import calcitriol
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_cubam_gc import lumen as delivered
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarrierCleavage(Component):
    """Legumain opens the delivered carrier and frees the steroid."""

    source = (
        "R-HSA-350158, LGMN Q99538 on GC P02774. Measured, PMID 10052453: "
        "megalin-dependent endocytosis of the carrier complex is required "
        "both to preserve 25(OH)D3 and to deliver the precursor for "
        "1,25(OH)2D3 generation, shown in proximal tubule and in "
        "megalin-null mice, which gives the direction and the purpose but "
        "no rate. Borrowed: the 1/(U T) dilute cleavage scale and the "
        "permissive acidic lumen that l09_ctsh, l09_tpp1 and l08_arsk use "
        "for lysosomal hydrolases in this cell, with water buffered. "
        "Assumed: one carrier-peptide equivalent per complex, the protein "
        "counted once and taken no further, and the enzyme retained. Not "
        "modeled: the asparaginyl specificity and cut sites, cubilin "
        "release, which this cell's route performs before delivery, and "
        "any further proteolysis of the peptides."
    )
    enzyme: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    steroid: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=cleavage * enzyme * complex,
        per_cycle=[spend(1, complex), form(1, steroid), form(1, peptides)],
        publish_extent=True,
    )


class OneAlphaHydroxylation(Component):
    """CYP27B1 makes the VDR ligand from the freed steroid."""

    source = (
        "CYP27B1 O15528, EC 1.14.15.18. Measured, PMID 9486994: "
        "inactivating mutations in the 25-hydroxyvitamin D3 "
        "1-alpha-hydroxylase gene cause pseudovitamin D-deficiency "
        "rickets, which is the human evidence that this gene carries the "
        "activity; the paper reports no kinetics. Borrowed from the "
        "CYP11A1 route of l03_star, the other mitochondrial P450 in this "
        "cell: reduced FDX1 read as the retained electron carrier with "
        "FDXR regenerating it, one NADPH and one O2 per oxygenation, and "
        "buffered water and protons. Assumed: a 1/(U U T) dilute "
        "coefficient at unit enzyme, carrier and substrate, and a 1 U "
        "NADPH midpoint so that the step slows when matrix NADPH is drawn "
        "down rather than depending on it linearly; the midpoint is "
        "positive, so the divisor is never zero. Not modeled: the "
        "24-hydroxylase route of CYP24A1 that competes for the same "
        "substrate and destroys the product, and the second and third "
        "electrons as separate transfers."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    steroid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    hydroxylate = cycle(
        rate=activity * enzyme * carrier * steroid * reduced / (midpoint + reduced),
        per_cycle=[spend(1, steroid), move(1, reduced, oxidized), spend(1, o2), form(1, product)],
        publish_extent=True,
    )


# Four new stocks, declared and started here only. Everything else is
# owned elsewhere: the delivered complex by l09_cubam_gc, reduced FDX1 by
# l03_star with its own supply and loss, matrix NADPH and NADP by
# l03_p5cs, matrix O2 by l03_tmlhe, and nuclear calcitriol by l05_vdr
# with the policies it owns. The delivered complex and the freed steroid
# are each spent by one component, so neither needs a policy.
lgmn = cell.stock(lysosome, "active_lgmn", U)
steroid = cell.stock(lysosome, "lysosomal_free_calcidiol", U)
# R-HSA-209766 puts a translocation between the lumen and the enzyme, so the
# cytosolic pool is declared here with the rest of this route; the transfer
# itself lives in l09_vitamin_d_exit, which imports both stocks from here.
cytosolic = cell.stock(cytosol, "cytosolic_free_calcidiol", U)
peptides = cell.stock(lysosome, "gc_carrier_peptide_equivalents", U)
cyp27b1 = cell.stock(matrix, "active_cyp27b1", U)
parts: tuple[Component, ...] = (
    CarrierCleavage(enzyme=lgmn, complex=delivered, steroid=steroid,
                    peptides=peptides).named("l10b_lgmn_gc_cleavage"),
    # The hydroxylation now takes the steroid from the cytosolic pool that
    # l09_vitamin_d_exit fills, so the lumenal pool is no longer read across
    # two membranes at once.
    OneAlphaHydroxylation(enzyme=cyp27b1, carrier=fdx1, steroid=cytosolic, product=calcitriol,
                          reduced=nadph, oxidized=nadp,
                          o2=oxygen).named("l10b_cyp27b1_one_alpha_hydroxylation"),
    synthesis(lgmn, 0.1 * U / T,
              source="Effective mature delivery balancing 1 U, as for CTSH and TPP1. Absorbs prolegumain maturation."),
    degradation(lgmn, 0.1 / T, source="Borrow the 10 T lysosomal hydrolase lifetime of CTSH."),
    synthesis(cyp27b1, 0.05 * U / T,
              source="Balanced supply at 1 U, on the FDX1 scale of l03_star. Absorbs the PTH, FGF23 and calcitriol feedback on this gene."),
    degradation(cyp27b1, 0.05 / T, source="Borrow the 20 T mitochondrial lifetime used for FDX1 and FDXR."),
)
# Both enzymes sit at their balanced cohorts; no freed steroid, peptide
# or calcitriol before a delivered complex arrives.
start: dict[Stock, Quantity] = {
    lgmn: 1 * U, cyp27b1: 1 * U, steroid: 0 * U, cytosolic: 0 * U, peptides: 0 * U,
}
