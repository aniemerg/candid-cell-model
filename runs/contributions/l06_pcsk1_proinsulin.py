"""P29120 PCSK1. Granule PC1/3 converts stored proinsulin into the insulin reserve.

PMID 9207799 (Jackson et al. 1997, Nat Genet; a patient compound
heterozygous for PC1 mutations): elevated plasma proinsulin with very
low insulin, read as defective prohormone processing. PMID 1528899
(Smeekens et al. 1992, PNAS; rat proinsulin I coexpressed with mouse
PC3 in COS-7 cells): PC3, the PC1/3 enzyme, generates mature insulin
and cuts preferentially at the B-chain to C-peptide junction. PMID
32291281 (Ramzy et al. 2020, Diabetes; human islets, histology and
pulse-chase): healthy human beta cells process proinsulin with PC1/3
and not PC2. PMID 3283564 (Davidson et al. 1988, Nature; rat granule
enzymes): the Arg31-Arg32 endopeptidase is a calcium-dependent acidic
protease compatible only with the intragranular environment.

The cell had soluble and zinc-bound proinsulin in the immature granule
(l08_znt8) and, separately, an interior insulin reserve with no source
(l11_kif5_insulin). The shared PC1/3 pool of l02_trh now joins them.
It cuts soluble granule proinsulin at the B-C junction, then the split
intermediate at the C-A junction, and the product enters the reserve
that kinesin-1, MYRIP and SNARE fusion already carry to the outside
pool the insulin receptor reads. The enzyme is read and retained.

Lifetime and availability: proinsulin leaves the pool that zinc
hexamers draw on, and mature insulin becomes available to transport
and release only as fast as PC1/3 and granule acid allow. With PC1/3
at zero proinsulin stays in the granule and the reserve stays empty,
the direction of the patient finding.

Each cut also leaves two basic residues after carboxypeptidase E
trimming, which is pooled into the cut. So one proinsulin becomes one
insulin, one C-peptide and four counted basic residues. Water is
buffered. Zinc-insulin crystallization and C-peptide release are not
modeled. The other PC1/3 substrates saturate the enzyme separately,
as in their own modules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_trh import pc1
from runs.contributions.l08_znt8 import acid, precursor
from runs.contributions.l11_kif5_insulin import reserve
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProinsulinConversion(Component):
    source = (
        "No kcat or Km is transcribed. Borrow the l02_trh PC1/3 law: "
        "1/T turnover at 1 U enzyme with a 1 U half-saturation shared by "
        "both proinsulin forms. Junction order from PMIDs 1528899 and "
        "3283564, with the second cut assumed half as fast as the first. "
        "Acid dependence from PMID 3283564 as a nondepleting gate on the "
        "l08_znt8 granule proton pool with an assumed 1 U midpoint, so "
        "the default 2 U gives two thirds of the full rate. Granule "
        "calcium is assumed permissive."
    )
    enzyme: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    split: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    connecting: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    acid_half = parameter(1 * U, within=(0.001, 1000))
    second = parameter(0.5, within=(0, 1))
    _rate = turnover * enzyme * protons / (acid_half + protons) / (half + precursor + split)
    first_cut = cycle(rate=_rate * precursor,
                      per_cycle=[move(1, precursor, split), form(2, residues)], publish_extent=True)
    second_cut = cycle(rate=second * _rate * split,
                       per_cycle=[move(1, split, mature), form(1, connecting), form(2, residues)],
                       publish_extent=True)


split, connecting, residues = states = tuple(cell.stock(cytosol, name, U) for name in (
    "beta_granule_split_proinsulin", "beta_granule_c_peptide", "beta_granule_basic_residue_equivalents",
))
parts: tuple[Component, ...] = (
    ProinsulinConversion(enzyme=pc1, protons=acid, precursor=precursor, split=split, mature=reserve,
                         connecting=connecting, residues=residues).named("l06_pcsk1_proinsulin_conversion"),
)
# Compare the insulin reserve, outside insulin and INSR occupancy at a matched
# proinsulin cohort across PC1/3 supply and granule V-ATPase. Proinsulin in
# soluble, hexamer and split forms plus reserve and later insulin states
# counts every exported chain once.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
