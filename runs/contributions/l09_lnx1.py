"""Q8TBB1 distinguishes RING-containing LNX1 from p70 scaffold.
PMID 16832352 reports JAM4-p70-NUMB association in vitro and
endocytosis in epithelial models. Use only a conditional p72 NUMB
cohort eligible for p80-dependent destruction. Its availability to
p70 and coexpression of both LNX1 forms are explicit assumptions.
JAM4 remains intact after entry. MAGI1 competes for exposed JAM4.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_igsf5 import surface
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JamEntry(Component):
    source = (
        "Assume dilute ternary association limits uptake at the MAGI1 "
        "docking scale of 1/T at unit NUMB and p70. Both adaptors "
        "return immediately. Omit recycling during short pulse."
    )
    scaffold: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    uptake = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=uptake * scaffold * adaptor * exposed,
                    per_cycle=[move(1, exposed, internal)])


class NumbSelection(Tagging):
    source = (
        "Q8TBB1, p72 NUMB. Borrow 1/(U² T) commitment with one "
        "cytosolic charged E2 package covering the degradation tag."
    )


p70, p80, numb, internal, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "lnx1_p70", "lnx1_p80", "numb_p72", "igsf5_internalized",
        "tagged_numb_p72", "proteasome_numb_p72", "numb_p72_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    JamEntry(scaffold=p70, adaptor=numb, exposed=surface, internal=internal),
    Access(pool=surface).named("surface_jam4_access"),
    NumbSelection(ligase=p80, donor=donor, client=numb, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_numb_p72"),
    Process(bound=busy, free=free, products=products).named("process_numb_p72"),
    *(rule for isoform in (p70, p80) for rule in (
        synthesis(isoform, 0 * U / T, source="Optional isoform pulses with finite NUMB."),
        degradation(isoform, 0.1 / T, source="Borrow 10 T cytosolic ligase lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (p70, p80, numb, internal, tagged, busy, products)}
