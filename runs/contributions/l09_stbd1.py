"""STBD1 packages cytosolic glycogen into the cargo that GAA digests.

O95210, PMID 27358407 (Sun et al. 2016, J Biol Chem; Stbd1 and GAA double
knockout mice): losing Stbd1 cut liver lysosomal glycogen by about 73% at
three months, so Stbd1 has the dominant role in glycogen transport to
lysosomes in liver. Human STBD1 expression restored it, and so did a mutant
lacking the Atg8-family interacting motif and a mutant carrying only the
N-terminal hydrophobic segment and the C-terminal CBM20 starch-binding
domain, which makes those two regions the critical ones. The GO row gives
lysosomal transport with glycogen as input.

l09_gaa delivers a sealed glycogen cargo tracer to the lysosome, where acid
alpha-glucosidase frees glucose for SLC45A1 export, but that sealed tracer
had no producer and stayed at zero. Give it one: STBD1 binds a residue of the
cytosolic glycogen that GYS1 extends in l10_glycogen and packages it, and the
carrier returns for the next round.

So cytosolic glycogen now reaches the lysosome and the glucose that comes
back, and this packaging competes with the phosphorylase route of l10_pygl
and with laforin for the same residues. The glycogen pulse is absent by
default, so nothing moves until it is supplied.

Because the AIM-less mutant worked in liver, no Atg8-family contact is
required here and GABARAP is not read. Compare lysosomal glucose and
hexokinase demand across STBD1 inputs at a matched glycogen pulse.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_gaa import sealed
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glycogen import glycogen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycogenPackaging(Component):
    source = (
        "PMID 27358407 for the requirement, the direction and the two "
        "critical regions. No rate, affinity or stoichiometry is reported. "
        "Assume one CBM20 contact per tracked residue, 1/(U T) binding on "
        "the 1 T scale this cell uses for cargo capture, 0.5/T escape and "
        "1 T to a sealed patch, matching the closure time in l09_phagophore. "
        "The carrier is released when the patch seals, so one STBD1 serves "
        "many patches; whether it instead travels to the lysosome is not "
        "resolved. One residue per sealed unit keeps the l09_gaa tracer "
        "convention, which stands for a much larger particle."
    )
    carrier: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    sealed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * carrier * residues,
                 per_cycle=[move(1, residues, held), spend(1, carrier)], publish_extent=True)
    let_go = cycle(rate=escape * held,
                   per_cycle=[move(1, held, residues), form(1, carrier)])
    seal = cycle(rate=closure * held,
                 per_cycle=[move(1, held, sealed), form(1, carrier)], publish_extent=True)


carrier = cell.stock(cytosol, "available_stbd1", U)
held = cell.stock(cytosol, "stbd1_glycogen", U)
# The glycogen residues keep their declaration, start and policy in
# l10_glycogen, and the sealed cargo its delivery in l09_gaa.
parts: tuple[Component, ...] = (
    GlycogenPackaging(carrier=carrier, residues=glycogen, held=held,
                      sealed=sealed).named("l09_stbd1_packages_glycogen"),
    Access(pool=carrier).named("l09_available_stbd1_access"),
    Access(pool=held).named("l09_stbd1_glycogen_access"),
    synthesis(carrier, 0 * U / T, source=(
        "Optional hepatocyte STBD1 cohort. The measured 1.43e6 total copies "
        "per cell and the 53 and 51 h half-lives are not mapped to U or T."
    )),
    degradation(carrier, 0.05 / T, source="Assume a 20 T membrane residence, as for other anchors."),
)
# Each held unit counts one STBD1 and one glycosyl residue, and the residue
# stays counted through the sealed cargo and the lysosomal tracer of l09_gaa.
start: dict[Stock, Quantity] = {carrier: 0 * U, held: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_stbd1 = measured_lifetime("STBD1", carrier)
parts = life_stbd1.renew(parts)
start.update(life_stbd1.start)
