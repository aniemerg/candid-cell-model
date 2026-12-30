"""UP-Q9BSH4. TACO1 holds the MT-CO1 message and doubles COX1 output.

UniProt Q9BSH4 (2026_04, read): TACO1 "Acts as a translational activator
of mitochondrially-encoded cytochrome c oxidase 1", binds the
mitoribosome (GO:0097177, IDA, PMID 39036954) and positively regulates
mitochondrial translation (GO:0070131, IDA, PMID 39036954). The entry
also cites PMID 19503089, the patient work that identified the gene
through a specific defect in COX1 synthesis. Only the entry was read.

l03_trmt61b translates the polyadenylated MT-CO1 message with the small
and large subunits and the shared peptide material, with no activator,
and l03_lactb2 now cleaves that message. Here free TACO1 binds the
message reversibly, and the bound message is translated at twice the
coefficient of the free one, with the same subunits, the same material
and the same product.

Another component sees COX1 supply swing with TACO1. More activator
means more new COX1 for the MITRAC route of l02_cox14 and l02_coa3,
more arrested ribosomes waiting for COX4 in l03_co1_arrest, and more
complex IV; it also draws more of the shared peptide material and more
subunit time away from the other mitochondrial messages. A bound
message is out of reach of TRMT61B marking and of LACTB2 cleavage while
held, so the activator also shelters it.

The m1A1472-marked form is not activated here: the entry says nothing
about it, and l03_trmt61b already halves output for that form. Which
part of the ribosome TACO1 contacts, and whether it acts on initiation
or elongation, are not resolved. MT-CO1 message starts empty, so the
default cell is unchanged. Messages are conserved across free and bound
forms. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_mrps10 import material, small
from runs.contributions.l03_trmt61b import co1, protein
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActivatorBinding(Component):
    source = (
        "UniProt Q9BSH4 for the activator role and the ribosome "
        "binding; no rate is given. Assumed: one TACO1 per message, "
        "1/(U T) capture and a 2 T stay, the scale the other matrix RNA "
        "factors use in l03_fastkd4 and l03_fastkd5. Both partners "
        "return when the complex parts."
    )
    factor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * factor * message,
                 per_cycle=[spend(1, factor), move(1, message, bound)], publish_extent=True)
    leave = cycle(rate=off * bound,
                  per_cycle=[move(1, bound, message), form(1, factor)])


class ActivatedOutput(Component):
    source = (
        "Same chemistry as the MT-CO1 translation of l03_trmt61b: one "
        "peptide material unit spent per chain, with both subunits and "
        "the template read and retained. Assumed twice its "
        "0.5/(U U U T) coefficient for the activated message, since the "
        "entry calls TACO1 an activator without giving a factor, and "
        "since patient cells keep some COX1 synthesis without it. The "
        "activator is retained with the message."
    )
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    translate = cycle(
        rate=activity * ssu * lsu * template * precursor,
        per_cycle=[spend(1, precursor), form(1, product)], publish_extent=True,
    )


free = cell.stock(matrix, "free_taco1", U)
bound = cell.stock(matrix, "taco1_poly_a_mt_co1", U)
# Measured: non-dividing primary human hepatocyte TACO1 half-lives
# 80.465 and 82.065 h (Mathieson et al., PMID 29449567, row 4736,
# gene-level). Mean on the 10 min per T clock of this family, applied to
# the free factor as a proxy. Niu PMID 35579278 EV2 Tab3 row 8576:
# 4.42e5 copies per hepatocyte, total, not mapped to U.
loss = 0.693147 / (81.265 * 6 * T)
parts: tuple[Component, ...] = (
    ActivatorBinding(factor=free, message=co1, bound=bound).named("l03b_taco1_co1_binding"),
    ActivatedOutput(ssu=small, lsu=mature_large, template=bound, precursor=material,
                    product=protein).named("l03b_taco1_activated_co1_output"),
    Access(pool=free).named("l03b_free_taco1_access"),
    Access(pool=bound).named("l03b_taco1_co1_access"),
    synthesis(free, loss * (1 * U), source="Balance one unit of free factor at the measured loss."),
    degradation(free, loss, source="Measured hepatocyte TACO1 half-life, PMID 29449567 row 4736."),
)
# The message, both subunits, the peptide material and the COX1 product
# keep their owners' policies in l03_trmt61b, l03_mrps10 and l06_mterf4.
# Illustrative: supply the message and compare new COX1 and complex IV
# with TACO1 at zero and at one unit.
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U}


# TACO1 (UniProt Q9BSH4, GO:0097177) supplies the matrix pool read by ActivatorBinding.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TACO1", free, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
