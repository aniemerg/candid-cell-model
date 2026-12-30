"""Q8IZ69 RHEA:42712 and human TRMT2A tRNA studies PMC10484741.
Resolve U54 on the Gln tRNA cohort following PUS3. This order is
illustrative, with no requirement for prior pseudouridylation implied.
Assume rapid SAM exchange, one methyl transfer, and 1/T processing
at unit enzyme and 4 U donor. Apply the existing QARS1 rate to both
forms. Count methylated molecules by extent once charged, and track
the SAM cost independently of aminoacylation. No assumed change to
affinity or decoding accuracy."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l05_pus3 import modified
from runs.contributions import l05_snat1 as q
from runs.contributions.l07_kmt2a import sam, sah


class GlnU54(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    charge = parameter(1 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    methylate = cycle(rate=activity * active * substrate * sam,
                      per_cycle=[move(1, substrate, marked), move(1, sam, sah)],
                      publish_extent=True)
    aminoacylate = cycle(rate=charge * ligase * marked * gln * atp,
                         per_cycle=[move(1, marked, charged), spend(1, gln),
                                    move(1, atp, amp), form(1, ppi)], publish_extent=True)


active = cell.stock(cytosol, "active_trmt2a", U)
marked = cell.stock(cytosol, "gln_trna_psi39_m5u54", U)
reaction = GlnU54(
    active=active,
    marked=marked,
    substrate=modified,
    sam=sam,
    sah=sah,
    ligase=q.qars1,
    gln=q.glutamine,
    atp=q.atp_c,
    charged=q.charged,
    amp=q.amp,
    ppi=q.ppi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    marked: 0 * U,
}


# TRMT2A (UniProt Q8IZ69, RHEA:42712) supplies the cytosol pool read by GlnU54.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TRMT2A", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
