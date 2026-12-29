"""P14635. Extend the shared late mitotic pulse to overlap with
CDC20 activity on CDK1-associated cyclin. Count one CDK1 in every
intermediate until release and one cyclin through peptide output.
PMID 16921258 (Xenopus extracts) motivates dissociation before
proteolysis. Timing relative to individual transfers is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ireb2 import cdk, pair
from runs.contributions.l09_fzr1 import charged_c, charged_s, ube2c, ube2s, tagged, early
from runs.contributions.l09_securin import paired
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CyclinCommitment(Component):
    source = (
        "Borrow l09_securin attachment factor and l09_fzr1 four-Ub "
        "representation (PMID 19822757). One UBE2C initiation, three "
        "UBE2S transfers. Assume the first transfer sequesters kinase "
        "from IRP2 phosphorylation. Assume 1 T dissociation after tagging "
        "and route free tagged cyclin into existing proteasome capture."
    )
    ligase: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    current: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(2 / (U * U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * opposed * current * charged,
                per_cycle=[move(1, current, modified), move(1, charged, idle)])


class CyclinRelease(Component):
    source = CyclinCommitment.source
    held: Stock = reads_amount(U)
    cdk: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    split = cycle(rate=release * held, per_cycle=[move(1, held, cyclin), form(1, cdk)],
                  publish_extent=True)


chain = tuple(cell.stock(cytosol, f"cdk1_cyclin_b1_ub_{n}", U) for n in range(1, 5))
parts: tuple[Component, ...] = (
    Access(pool=pair).named("ccnb1_cdk1_access"),
    *(CyclinCommitment(ligase=early, opposed=paired, current=current, modified=product,
                       charged=charged_s if i else charged_c, idle=ube2s if i else ube2c)
      .named(f"cdc20_cyclin_b1_transfer_{i+1}")
      for i, (current, product) in enumerate(zip((pair, *chain[:-1]), chain))),
    CyclinRelease(held=chain[-1], cdk=cdk, cyclin=tagged),
)
start: dict[Stock, Quantity] = dict.fromkeys(chain, 0 * U)
