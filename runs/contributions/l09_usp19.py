"""O94966 and PMID 33978709. In hypoxia-responsive mammalian
cells ER USP19 removes the K119 tag on FUNDC1 at contacts.
Include a MARCH5-dependent disposal branch (Chen et al. 2017,
cited in PMC8127008). Hypothesize that recovered receptor patches
are accessible again to ULK1 and CK2. No direct LC3 activation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_mito_ulk1 import fundc1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ContactRescue(Component):
    source = (
        "Assume 1 T cleavage at unit active USP19, matching MARCH5 "
        "tagging at unit ligase and donor. Represent one degradation "
        "tag package per substrate without presuming chain length or "
        "linkage. Keep released material uncharged. Assume rapid "
        "extraction on commitment to proteasome capture."
    )
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    rescue = cycle(rate=activity * enzyme * tagged,
                   per_cycle=[move(1, tagged, receptor), form(1, recovered)],
                   publish_extent=True)


usp19, march5, tagged, recovered, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "er_contact_usp19", "outer_membrane_march5", "fundc1_k119ub",
        "released_fundc1_tag_packages", "proteasome_fundc1", "fundc1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    Tagging(ligase=march5, client=fundc1, donor=donor, tagged=tagged).named("march5_fundc1"),
    ContactRescue(enzyme=usp19, tagged=tagged, receptor=fundc1, recovered=recovered),
    Access(pool=tagged).named("fundc1_k119_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_fundc1"),
    Process(bound=busy, free=free, products=products).named("process_fundc1"),
    *(synthesis(s, 0 * U / T, source="Optional active contact cohort.") for s in (usp19, march5)),
    *(degradation(s, 0.1 / T, source="Borrow NEDD4L 10 T lifetime.") for s in (usp19, march5)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (usp19, march5, tagged, recovered, busy, products)}
