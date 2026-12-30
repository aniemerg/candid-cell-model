"""R-HSA-5358484. The four methylations, and what they cost: five SAM
per elongation factor once the transfer step is counted.

This continues the path l05_dph1_dph2 started and l05_dph6 ends.
UniProt Q9H2P9, recommended name diphthine methyl ester synthase,
EC 2.1.1.314: an S-adenosyl-L-methionine-dependent methyltransferase
that catalyses four methylations of the modified target histidine of
translation elongation factor 2 to form an intermediate called
diphthine methyl ester, the second step of diphthamide biosynthesis
(PubMed 23486472, Wei et al., J Biol Chem 2013, with the rest by
similarity to the yeast enzyme P32469). Its one catalytic activity
entry is written exactly as 2-[(3S)-amino-3-carboxypropyl]-L-histidyl-
[translation elongation factor 2] + 4 S-adenosyl-L-methionine =
diphthine methyl ester-[translation elongation factor 2] + 4
S-adenosyl-L-homocysteine + 3 H(+). The entry places it in the
cytosol by its GO line and gives no subunit.

What limits the step: the ACP-modified factor from l05_dph1_dph2, the
enzyme, and above all SAM. Four methyl groups per factor come out of
the one shared pool that MAT2A fills and that KMT2A histone
methylation and the DTWD2 tRNA transfer draw on, so with the one SAM
of the transfer step a single elongation factor costs five SAM to
mature, and four S-adenosyl-L-homocysteine are returned to the pool
that feeds back on MAT2A. A cell maturing a cohort of elongation
factor therefore competes directly with histone methylation for the
donor, which is the connection worth running: vary the ACP-factor
cohort at fixed MAT2A and compare H3K4 methylation states with
diphthine methyl ester formed.

Where the product goes next: diphthine methyl ester is not yet
diphthine. Reactome puts a DPH7 step between them, hydrolysing the
methyl ester, and this cell has no DPH7, so the ester accumulates and
the diphthine pool that l05_dph6 amidates still has no producer. That
one remaining gap is named here rather than papered over by writing
diphthine directly, which would contradict the four-methyl
stoichiometry the entry gives. With DPH7 added the chain closes:
nascent factor, ACP transfer, four methylations, ester hydrolysis,
amidation, mature factor.

Absorbed or unresolved: the four successive transfers are lumped into
one cycle, so no partly methylated factor is resolved and the enzyme
cannot be caught holding a half-finished substrate; the entry treats
them as one reaction and the event does too. The three protons of the
written reaction are buffered, as everywhere in this cell. No
measured rate or affinity exists for the human enzyme in the entry,
so the turnover borrows the unit-input scale of the transfer step.
No abundance or half-life estimate was supplied for DPH5.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dph1_dph2 import modified as acp_factor
from runs.contributions.l07_kmt2a import sah, sam
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class QuadrupleMethylation(Component):
    source = (
        "UniProt Q9H2P9 EC 2.1.1.314 with PubMed 23486472. The "
        "stoichiometry is the entry's catalytic activity: four SAM "
        "spent and four SAH formed per factor, protons buffered. "
        "Borrow the l04_dtwd2 and l05_dph1_dph2 unit-input scale of "
        "1/(U² T) at unit enzyme and donor for the lumped four "
        "transfers, linear in the dilute regime. The enzyme is "
        "retained."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    methylate = cycle(
        rate=activity * enzyme * donor * substrate,
        per_cycle=[move(1, substrate, product), spend(4, donor), form(4, spent)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_dph5", U)
product = cell.stock(cytosol, "diphthine_methyl_ester_eef2", U)
# DPH5 (UniProt Q9H2P9, RHEA:42652) supplies the cytosol pool read by QuadrupleMethylation.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DPH5", enzyme, 0.1 * U / T,
    source='Assume balanced supply at 1 U, as for DPH6 in l05_dph6.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    QuadrupleMethylation(enzyme=enzyme, donor=sam, spent=sah, substrate=acp_factor,
                         product=product).named("l05_dph5_four_methylations"),
    # The ACP factor is now drawn by this one step only, so it needs no
    # policy; SAM keeps the one of l07_kmt2a, and SAH and the ester are
    # only formed here.
    *expression_birth.parts,
    degradation(enzyme, 0.1 / T, source="Borrow the 10 T mean lifetime used for DPH6."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, product: 0 * U}
start.update(expression_birth.start)
