"""P20142 PGC (progastricsin, pepsinogen C). A secreted zymogen that
gastric acid turns into the protease gastricsin.

UniProt P20142: secreted; signal 1..16, activation peptide 17..59,
gastricsin chain 60..388; hydrolyzes a variety of proteins, with
preferential cleavage at Tyr-|-Xaa bonds, more restricted than
pepsin A, and high activity on hemoglobin in the assay. PMID 6816595
(Foltmann and Jensen, Eur J Biochem 1982, human protein) follows the
intermediates of acid activation and the released propart. PMID
9406551 (Khan et al., Nat Struct Biol 1997) is the structure of an
activation intermediate. PMID 3335549 is the gene.

Clients: the zymogen itself, which loses one 43-residue propart, and
luminal protein substrates. Gate and material link: the secreted
acid of the gastric H/K pump in l08_atp4a. Activation and digestion
are permitted by that acid, and each peptide bond cut at low pH
takes up about one proton on the new amino end, the acid limit of
the pH-stat relation for protein hydrolysis (Adler-Nissen, Enzymic
Hydrolysis of Food Proteins, 1986). So the PKA, ezrin and pump
targeting route decides how much gastricsin forms, and zymogen and
luminal protein buffer the acid the pump has secreted. With a pump
reserve and a zymogen pulse supplied, vary PKIG or the luminal
protein load and compare active gastricsin, cut bonds and remaining
secreted acid. PGC is conserved over zymogen + gastricsin apart from
supply and washout, with one propart per activation. Cut bonds equal
protons taken up.

Absorbed or unresolved: chief cells make the zymogen and parietal
cells the acid; both are indexed to the one gastric lumen pool used
by l08_atp4a, and the route is off without a zymogen pulse. The
acid stock counts new secreted protons and cannot give pH, so a
saturable permission with a 1 U midpoint stands in for the pH
dependence. Activation intermediates are not resolved and the
propart is one piece. Substrate is counted as accessible bonds with
no sequence. Pepsin A, mucus, product inhibition by the propart and
loss of activity at neutral pH are not modeled. Rates are assumed
model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_atp4a import h_out as acid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZymogenActivation(Component):
    source = (
        "PMID 6816595 and PMID 9406551 for acid activation with "
        "intermediates. Assume a slow acid-permitted first-order "
        "conversion at 0.2/T and conversion assisted by active "
        "gastricsin at 1/(U T). One propart and one proton equivalent "
        "per activation."
    )
    zymogen: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    propart: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    spontaneous = parameter(0.2 / T, nonnegative=True)
    assisted = parameter(1 / (U * T), nonnegative=True)
    _permit = acid / (1 * U + acid)
    alone = cycle(rate=spontaneous * zymogen * _permit,
                  per_cycle=[move(1, zymogen, enzyme), form(1, propart), spend(1, acid)],
                  publish_extent=True)
    helped = cycle(rate=assisted * enzyme * zymogen * _permit,
                   per_cycle=[move(1, zymogen, enzyme), form(1, propart), spend(1, acid)],
                   publish_extent=True)


class LuminalDigestion(Component):
    source = (
        "UniProt P20142 catalytic activity. Assume 1/T turnover at "
        "unit enzyme, a 1 U apparent Km for accessible bonds and the "
        "same acid permission as activation. The enzyme is retained. "
        "One proton equivalent per bond cut, the low-pH limit."
    )
    enzyme: Stock = reads_amount(U)
    bonds: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    digest = cycle(rate=turnover * enzyme * acid / (1 * U + acid) * bonds / (1 * U + bonds),
                   per_cycle=[move(1, bonds, cut), spend(1, acid)], publish_extent=True)


zymogen = cell.stock(cytosol, "gastric_lumen_progastricsin", U)
enzyme = cell.stock(cytosol, "gastric_lumen_gastricsin", U)
propart = cell.stock(cytosol, "gastric_lumen_pgc_propart", U)
# Accessible Tyr-|-Xaa-like bonds of luminal protein, an input pulse.
bonds = cell.stock(cytosol, "gastric_lumen_protein_cleavable_bonds", U)
cut = cell.stock(cytosol, "gastric_lumen_protein_cut_bonds", U)
parts: tuple[Component, ...] = (
    ZymogenActivation(zymogen=zymogen, enzyme=enzyme, propart=propart,
                      acid=acid).named("l05_pgc_acid_activation"),
    LuminalDigestion(enzyme=enzyme, bonds=bonds, cut=cut, acid=acid).named("l05_gastricsin_digestion"),
    # Two activation routes and washout draw on the zymogen.
    Access(pool=zymogen).named("l05_progastricsin_access"),
    synthesis(zymogen, 0 * U / T, source="Optional chief-cell progastricsin secretion pulse."),
    *(degradation(state, 0.1 / T, source=(
        "Assume 10 T luminal residence for zymogen and enzyme, "
        "standing in for emptying of the lumen."
    )) for state in (zymogen, enzyme)),
)
start: dict[Stock, Quantity] = {
    zymogen: 0 * U, enzyme: 0 * U, propart: 0 * U, bonds: 0 * U, cut: 0 * U,
}
