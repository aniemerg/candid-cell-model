"""Q8TET4. Neutral alpha-glucosidase C frees glucose from glycogen ends.

PMID 12370436 (Hirschhorn 2002): GANC is a glycosyl hydrolase
family 31 paralog of the other human alpha-glucosidases, is
involved in glycogen metabolism, and has a common null allele.
UniProt assigns hydrolysis of terminal non-reducing 1,4-linked
alpha-glucose (EC 3.2.1.20, by similarity). No kinetic constants.

N-glycan processing. The GO:0006491 term is IBA, inferred from the
family that includes ER glucosidase II. No experiment places GANC
on a glycoprotein glycan, so no ER step is added. Glucose trimming
of N-glycans stays with l02_loop_mogs and l02_prkcsh.

Coded step. An optional cytosolic GANC cohort hydrolyzes accessible
linear glycogen residues, the pool that the phosphorylases shorten,
to free cytosolic glucose. Second mechanism: unlike phosphorolysis,
which uses Pi and yields glucose 1-phosphate, this product must be
trapped by hexokinase at one ATP each (l10_agl) or can leave on the
glucose carriers. Compare G1P, free glucose, ATP use and glucose
exit at matched glycogen and phosphorylase as GANC varies. The
default of zero matches carriers of the null allele.

Assumed: glycogen as the neutral-pH substrate in cells, and a rate
one tenth of the phosphorylase unit scale. Water buffered. Maltose
and short dextrins are not separate stocks. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l10_glycogen import glycogen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeutralGlucosidase(Component):
    source = (
        "PMID 12370436 and EC 3.2.1.20. Assumed 0.1/(U T), a tenth of "
        "the 1/(U T) dilute scale used for phosphorylase and "
        "debranching. One glucose per hydrolyzed terminal residue. "
        "The enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * residues,
                      per_cycle=[move(1, residues, sugar)], publish_extent=True)


active = cell.stock(cytosol, "cytosolic_active_ganc", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional GANC cohort. Abundance not supplied."),
    degradation(active, 0.05 / T, source="Borrow the 20 T lifetime used for PYGB."),
    NeutralGlucosidase(enzyme=active, residues=glycogen,
                       sugar=glucose).named("l02b_ganc_glycogen_hydrolysis"),
)
# Glycogen residues + G1P + free glucose + G6P counts glucosyl units.
start: dict[Stock, Quantity] = {active: 0 * U}


# GANC (UniProt Q8TET4, GO:0004558) supplies the cytosol pool read by NeutralGlucosidase.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GANC", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
