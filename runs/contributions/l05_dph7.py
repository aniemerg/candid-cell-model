"""R-HSA-5358475. What limits the DPH6 amidation is that its
substrate had no producer. DPH7 makes it, and the path closes.

l05_dph6 ligates ammonium to diphthine-eEF2 with one ATP, the last
step of diphthamide synthesis, and it says plainly that it holds the
earlier processing implicit, so its diphthine pool started and stayed
at zero whatever else the cell did. l05_dph1_dph2 then supplied the
ACP transfer and l05_dph5 the four methylations, which end at
diphthine methyl ester, one step short. This file is that step.

UniProt Q9BTV6, DPH7, also called WD repeat-containing protein 85,
EC 3.1.1.97: catalyses the demethylation of diphthine methyl ester to
form diphthine, an intermediate of diphthamide biosynthesis on the
histidine of EEF2 (PubMed 19965467, Carette et al., Science 2009;
PubMed 23486472, Wei et al., J Biol Chem 2013, with the mechanism by
similarity to the yeast protein P38332). Its one catalytic activity
entry, RHEA:42656, is written as diphthine methyl ester-[translation
elongation factor 2] + H2O = diphthine-[translation elongation factor
2] + methanol + H(+). It interacts with INCA1 (PubMed 21750715) and
sits in the cytoplasm by its GO line.

What the chain now costs, end to end, per elongation factor: one SAM
for the ACP transfer, four more for the methylations, one methanol
released here, then one ATP to AMP and pyrophosphate with one
ammonium for the amidation. Five SAM and one ATP per mature factor,
and the DPH1:DPH2 complex that starts it needs two cytosolic
[4Fe-4S] clusters of its own before it works at all. So the supply of
mature, diphthamide-bearing eEF2 that l06_eef2 uses for translocation
is now conditional on cluster assembly, on the SAM pool that histone
methylation and tRNA modification share, and on ammonium, rather than
being an unconditional stock.

What limits this step: the methyl ester from l05_dph5 and the enzyme.
What its product changes next: every diphthine formed here is one
more factor that DPH6 can finish, and the amidation is where the ATP
and the ammonium of l12_upb1 are spent, so a cell short of either now
accumulates diphthine instead of mature factor.

Absorbed or unresolved: water and the released proton are buffered,
as everywhere in this cell. Methanol is formed into a new cytosolic
pool with no consumer, which is left open rather than discarded; the
only other methanol in the cell is the nucleoplasmic PPME1 product of
l09_lcmt1 and the two are not pooled, since the compartments differ.
INCA1 is not modeled. No measured rate exists for the human enzyme,
so the turnover borrows the unit-input scale of the neighbouring
steps. No abundance or half-life estimate was supplied for DPH7.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_dph5 import product as ester
from runs.contributions.l05_dph6 import pending as diphthine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EsterHydrolysis(Component):
    source = (
        "UniProt Q9BTV6 EC 3.1.1.97, RHEA:42656, with PubMed 19965467 "
        "and PubMed 23486472. One methanol per factor, water and the "
        "proton buffered. Borrow the 1/(U T) unit-input turnover of "
        "the neighbouring diphthamide steps, linear in substrate in "
        "the dilute regime. The enzyme is retained."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * ester,
        per_cycle=[move(1, ester, product), form(1, alcohol)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_dph7", U)
alcohol = cell.stock(cytosol, "cytosolic_methanol", U)
parts: tuple[Component, ...] = (
    EsterHydrolysis(enzyme=enzyme, ester=ester, product=diphthine,
                    alcohol=alcohol).named("l05_dph7_ester_hydrolysis"),
    # The ester is drawn by this one step and the diphthine pool keeps
    # its owner in l05_dph6, which draws it once. Methanol is only
    # formed here.
    synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U, as for DPH5 and DPH6."),
    degradation(enzyme, 0.1 / T, source="Borrow the 10 T mean lifetime used for DPH6."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, alcohol: 0 * U}


# DPH7 (UniProt Q9BTV6, RHEA:42656) supplies the cytosol pool read by EsterHydrolysis.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "DPH7", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
